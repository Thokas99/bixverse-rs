//! Network preparation for hdWGCNA: gene selection, metacells and the normalised metacell
//! expression matrix that the WGCNA stages consume.
//!
//! Follows the behaviour of hdWGCNA's `SelectNetworkGenes(gene_select = "fraction")`,
//! `MetacellsByGroups`, `NormalizeMetacells` and `SetDatExpr`, observed from the package's
//! outputs. Metacell centres are drawn at random, so results match R in distribution, not in
//! draws. Not covered: `gene_select = "variable" | "custom"`, `mode = "sum"` and non-count layers.
//!
//! Metacells come from [`bootstrapped_metacells_on_store`] and the normalised layer from
//! [`aggregate_meta_cells`], so both share the store's definition of the normalised values
//! (`norm_value`, `f32`).

use bixverse_methods::methods::coremo::intersection_size_sorted;
use faer::Mat;
use faer::MatRef;
use rayon::prelude::*;

use crate::mc_generation::generate::bootstrapped_metacells_on_store;
use crate::mc_generation::hdwgcna_meta_cells::BootstrappedMetaCellParams;
use crate::prelude::*;

/// Default `k` of `MetacellsByGroups`: cells per metacell, the centre included.
const DEFAULT_K: usize = 25;
/// Default `max_shared` of `MetacellsByGroups`.
const DEFAULT_MAX_SHARED: usize = 15;
/// Default `min_cells` of `MetacellsByGroups`.
const DEFAULT_MIN_CELLS: usize = 100;
/// Default `target_metacells` of `MetacellsByGroups`.
const DEFAULT_TARGET_METACELLS: usize = 1000;
/// Default `max_iter` of `MetacellsByGroups`.
const DEFAULT_MAX_ITER: usize = 5000;
/// Default seed of the centre draws.
const DEFAULT_SEED: u32 = 42;
/// Default `scale.factor` of Seurat's `NormalizeData`.
pub const DEFAULT_TARGET_SIZE: f32 = 1e4;
/// Metacells that a group must keep to be retained; `MetacellsByGroups` returns `NULL` below it.
const MIN_METACELLS_PER_GROUP: usize = 2;
/// kNN method matching `FNN::knn.index`, which `MetacellsByGroups` uses.
const KNN_METHOD: &str = "exhaustive";
/// Distance of the kNN search.
const KNN_DISTANCE: &str = "euclidean";
/// Column marker of a gene that is not selected.
const ABSENT: usize = usize::MAX;

/// Parameters of [`build_metacells`], named as in `MetacellsByGroups`.
#[derive(Clone, Debug)]
pub struct MetacellParams {
    /// Cells per metacell (the centre and its `k - 1` nearest neighbours).
    pub k: usize,
    /// Largest number of cells two metacells of one group may share.
    pub max_shared: usize,
    /// Groups with fewer cells are dropped.
    pub min_cells: usize,
    /// Upper bound on metacells per group.
    pub target_metacells: usize,
    /// Upper bound on candidate centres tried per group.
    pub max_iter: usize,
    /// Seed of the centre draws; group `g` uses `seed + g`.
    pub seed: u32,
    /// Library size the aggregated counts are normalised to.
    pub target_size: f32,
}

impl Default for MetacellParams {
    /// The defaults of `MetacellsByGroups`.
    ///
    /// ### Returns
    ///
    /// The default parameters.
    fn default() -> Self {
        Self {
            k: DEFAULT_K,
            max_shared: DEFAULT_MAX_SHARED,
            min_cells: DEFAULT_MIN_CELLS,
            target_metacells: DEFAULT_TARGET_METACELLS,
            max_iter: DEFAULT_MAX_ITER,
            seed: DEFAULT_SEED,
            target_size: DEFAULT_TARGET_SIZE,
        }
    }
}

/// Metacells across groups.
#[derive(Clone, Debug)]
pub struct Metacells {
    /// Cells of each metacell, centre last as in hdWGCNA's `cells_merged`.
    pub windows: Vec<Vec<usize>>,
    /// Group of each metacell, as given in `group_of_cell`.
    pub group: Vec<usize>,
    /// Metacells x genes in the order of `windows`: summed raw counts and the normalised layer
    /// of [`aggregate_meta_cells`].
    pub aggregated: CompressedSparseData2<u32, f32>,
}

/// Genes detected in at least `round(fraction * n)` cells of any group.
///
/// Equals `SelectNetworkGenes(gene_select = "fraction", group.by = ...)`: counts are binarised,
/// the threshold is per group and uses R's round-half-to-even, and the groups are visited in order
/// of first appearance. Genes come out grouped that way, ascending within a group, without repeats.
///
/// Cells are read raw (the normalised layer is never touched) in one block per rayon thread, each
/// block filling its own `groups x genes` detection counts that are summed at the end.
///
/// ### Params
///
/// * `reader` - Cell-major raw counts
/// * `group_of_cell` - Group id of every cell, one entry per cell of the reader; dense ids
///   `0..n_groups`, as each block holds `n_groups x genes` counts
/// * `fraction` - Fraction of a group's cells a gene must be detected in
///
/// ### Returns
///
/// Gene indices in hdWGCNA's order.
pub fn select_genes_by_fraction<S: SingleCellReading>(
    reader: &S,
    group_of_cell: &[usize],
    fraction: f64,
) -> Result<Vec<usize>, ScErrors> {
    let dims = reader.dims();
    if group_of_cell.len() != dims.total_cells {
        return Err(CoreErrors::InvalidArgument(format!(
            "group_of_cell has {} entries for {} cells",
            group_of_cell.len(),
            dims.total_cells
        ))
        .into());
    }
    if !(0.0..=1.0).contains(&fraction) {
        return Err(CoreErrors::InvalidArgument(
            "fraction must be between zero and one".to_owned(),
        )
        .into());
    }
    let n_genes = dims.total_genes;
    let n_groups = group_of_cell.iter().max().map_or(0, |&g| g + 1);
    let mut size = vec![0usize; n_groups];
    let mut order: Vec<usize> = Vec::new();
    for &g in group_of_cell {
        if size[g] == 0 {
            order.push(g);
        }
        size[g] += 1;
    }

    // Group-major counts of cells with the gene detected, one accumulator per block.
    let cells: Vec<usize> = (0..dims.total_cells).collect();
    let block = cells.len().div_ceil(rayon::current_num_threads()).max(1);
    let detected = cells
        .par_chunks(block)
        .map(|block_cells| -> Result<Vec<u32>, ScErrors> {
            reader.prefetch_cells(block_cells);
            let mut acc = vec![0u32; n_groups * n_genes];
            for &cell in block_cells {
                let row = &mut acc[group_of_cell[cell] * n_genes..][..n_genes];
                for &gene in &reader.read_cell_raw(cell)?.indices {
                    row[gene as usize] += 1;
                }
            }
            Ok(acc)
        })
        .try_reduce_with(|mut a, b| {
            a.iter_mut().zip(&b).for_each(|(x, y)| *x += y);
            Ok(a)
        })
        .transpose()?
        .unwrap_or_else(|| vec![0u32; n_groups * n_genes]);

    let mut seen = vec![false; n_genes];
    let mut genes = Vec::new();
    for g in order {
        let threshold = (fraction * size[g] as f64).round_ties_even();
        for (gene, &n) in detected[g * n_genes..][..n_genes].iter().enumerate() {
            if f64::from(n) >= threshold && !seen[gene] {
                seen[gene] = true;
                genes.push(gene);
            }
        }
    }
    Ok(genes)
}

/// Largest number of cells shared by two windows.
///
/// Parallel over the first window of each pair.
///
/// ### Params
///
/// * `windows` - Cells of every metacell
///
/// ### Returns
///
/// The largest pairwise intersection, `0` for fewer than two windows.
pub fn max_pairwise_overlap(windows: &[Vec<usize>]) -> usize {
    let sorted: Vec<Vec<usize>> = windows
        .iter()
        .map(|w| {
            let mut w = w.clone();
            w.sort_unstable();
            w
        })
        .collect();
    sorted
        .par_iter()
        .enumerate()
        .map(|(i, a)| {
            sorted[i + 1..]
                .iter()
                .map(|b| intersection_size_sorted(a, b))
                .max()
                .unwrap_or(0)
        })
        .max()
        .unwrap_or(0)
}

/// Metacells within groups, as `MetacellsByGroups`.
///
/// Groups under `min_cells` are dropped. Per group [`bootstrapped_metacells_on_store`] runs on the
/// group's cells with an exhaustive Euclidean kNN (as `FNN::knn.index`) of `k - 1` neighbours, so
/// centres are drawn at random and accepted when no earlier centre shares more than `max_shared`
/// cells. A group that ends with fewer than two metacells is dropped, where R returns `NULL` for
/// the group.
///
/// ### Params
///
/// * `f_path_cell` - Path to the cell-major `counts_cells.bin` store
/// * `embedding` - Cells x dimensions, one row per cell of the store (hdWGCNA uses the harmony
///   reduction)
/// * `group_of_cell` - Group id of every cell, dense ids `0..n_groups` (memory grows with the
///   largest id)
/// * `params` - See [`MetacellParams`]
///
/// ### Returns
///
/// The metacells, groups in ascending id order.
pub fn build_metacells(
    f_path_cell: &str,
    embedding: MatRef<f32>,
    group_of_cell: &[usize],
    params: &MetacellParams,
) -> Result<Metacells, ScErrors> {
    let dims = ParallelSparseReader::new(f_path_cell)?.dims();
    if embedding.nrows() != dims.total_cells {
        return Err(CoreErrors::InvalidArgument(format!(
            "the embedding has {} rows for {} cells in the store",
            embedding.nrows(),
            dims.total_cells
        ))
        .into());
    }
    if group_of_cell.len() != embedding.nrows() {
        return Err(CoreErrors::InvalidArgument(format!(
            "group_of_cell has {} entries for {} embedded cells",
            group_of_cell.len(),
            embedding.nrows()
        ))
        .into());
    }
    if params.k < 2 {
        return Err(CoreErrors::InvalidArgument(format!(
            "metacells need k of at least two, got {}",
            params.k
        ))
        .into());
    }
    let n_groups = group_of_cell.iter().max().map_or(0, |&g| g + 1);
    let mut members = vec![Vec::new(); n_groups];
    for (cell, &g) in group_of_cell.iter().enumerate() {
        members[g].push(cell);
    }
    let bootstrap = BootstrappedMetaCellParams {
        max_shared: params.max_shared,
        target_no_metacells: params.target_metacells,
        max_iter: params.max_iter,
        knn_params: KnnParams {
            knn_method: KNN_METHOD.to_owned(),
            ann_dist: KNN_DISTANCE.to_owned(),
            k: params.k - 1,
            ..KnnParams::default()
        },
    };

    let mut windows = Vec::new();
    let mut group = Vec::new();
    let (mut data, mut data_norm, mut indices) = (Vec::new(), Vec::new(), Vec::new());
    let mut indptr: Vec<u64> = vec![0];
    let n_genes = dims.total_genes;
    for (g, cells) in members.iter().enumerate() {
        if cells.is_empty() || cells.len() < params.min_cells {
            continue;
        }
        if cells.len() < params.k {
            return Err(CoreErrors::InvalidArgument(format!(
                "a group of {} cells cannot give metacells of k = {}",
                cells.len(),
                params.k
            ))
            .into());
        }
        let res = bootstrapped_metacells_on_store(
            f_path_cell,
            None,
            Some(embedding),
            None,
            Some(cells),
            &bootstrap,
            params.target_size,
            params.seed as usize + g,
            0,
        )?;
        if res.metacells.len() < MIN_METACELLS_PER_GROUP {
            continue;
        }
        let agg = res.aggregated;
        let offset = indptr[indptr.len() - 1];
        indptr.extend(agg.indptr[1..].iter().map(|p| p + offset));
        data.extend(agg.data);
        data_norm.extend(agg.data_2.expect("aggregation writes the normalised layer"));
        indices.extend(agg.indices);
        group.extend(std::iter::repeat_n(g, res.metacells.len()));
        windows.extend(res.metacells);
    }
    let aggregated = CompressedSparseData2::new_csr(
        &data,
        &indices,
        &indptr,
        Some(&data_norm),
        (windows.len(), n_genes),
    );
    Ok(Metacells {
        windows,
        group,
        aggregated,
    })
}

/// The normalised layer of aggregated metacells as a dense matrix of selected genes.
///
/// Together with [`aggregate_meta_cells`] this is `NormalizeMetacells` followed by `SetDatExpr`:
/// the normalisation total is taken over all genes, not only `genes`. Genes absent from a row
/// are zero, as `log1p(0)`.
///
/// ### Params
///
/// * `aggregated` - Metacells x genes with the normalised layer in `data_2`, CSR
/// * `rows` - Rows to return, in output order (for example one cell type's metacells)
/// * `genes` - Gene indices to return, in output column order, without repeats
///
/// ### Returns
///
/// `rows.len() x genes.len()`, the `datExpr` of `SetDatExpr`.
pub fn dense_normalised_layer<T: BixverseFloat>(
    aggregated: &CompressedSparseData2<u32, f32>,
    rows: &[usize],
    genes: &[usize],
) -> Result<Mat<T>, ScErrors> {
    let norm = aggregated.data_2.as_ref().ok_or_else(|| {
        CoreErrors::InvalidArgument("the aggregated metacells carry no normalised layer".to_owned())
    })?;
    let (n_rows, n_genes) = aggregated.shape;
    if let Some(&bad) = rows.iter().find(|&&r| r >= n_rows) {
        return Err(CoreErrors::InvalidArgument(format!(
            "row {bad} is out of range for {n_rows} metacells"
        ))
        .into());
    }
    let mut column_of = vec![ABSENT; n_genes];
    for (col, &g) in genes.iter().enumerate() {
        if g >= n_genes || column_of[g] != ABSENT {
            return Err(CoreErrors::InvalidArgument(format!(
                "gene index {g} is out of range for {n_genes} genes or repeated"
            ))
            .into());
        }
        column_of[g] = col;
    }
    let mut out = Mat::<T>::zeros(rows.len(), genes.len());
    for (i, &r) in rows.iter().enumerate() {
        for p in aggregated.indptr[r] as usize..aggregated.indptr[r + 1] as usize {
            let col = column_of[aggregated.indices[p] as usize];
            if col != ABSENT {
                out[(i, col)] = T::from_f32(norm[p]).expect("f32 converts to every float type");
            }
        }
    }
    Ok(out)
}
