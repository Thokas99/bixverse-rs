//! cNMF-style gene scores and TPM spectra for NMF programmes.
//!
//! An NMF fit on the highly variable genes only says how much of each
//! programme every cell uses. To read the programmes off the whole transcriptome,
//! cNMF regresses every gene on the usages (the gene score) and refits the
//! spectra on TPM (the TPM spectra). [spectra_score] does both in one streamed
//! pass over the genes of a gene-major store, without ever densifying the counts.
//!
//! Everything that already existed is reused: the exact non-negative solver
//! [nnls_gram], the readers of the store and faer for the small `k x k` algebra.

use indexmap::IndexSet;
use rayon::prelude::*;

use faer::{Mat, MatRef, Side};

use crate::prelude::*;
use bixverse_core::core::math::linear_algebra::nnls_gram;

/// Scale of the TPM layer: counts divided by the library size, times a million.
const TPM_SCALE: f64 = 1e6;

/// Standard deviation below which a gene is scored 0.
///
/// cNMF floors the variance at `1e-12` before dividing by the standard
/// deviation, which is the same floor.
const SD_FLOOR: f64 = 1e-6;

/// Default number of genes read per block.
///
/// One block holds the stored counts of this many genes for the kept cells, so it
/// bounds the peak memory of the pass.
const DEFAULT_GENE_BLOCK: usize = 1024;

/// Default number of top genes kept per programme.
const DEFAULT_N_TOP_GENES: usize = 100;

////////////
// Params //
////////////

/// Parameters of [spectra_score].
///
/// ### Fields
///
/// * `n_top_genes` - Number of top-scoring genes returned per programme.
/// * `gene_block` - Genes read per block from the gene-major store.
#[derive(Clone, Copy, Debug)]
pub struct SpectraScoreParams {
    /// Number of top-scoring genes returned per programme.
    pub n_top_genes: usize,
    /// Genes read per block from the gene-major store.
    pub gene_block: usize,
}

impl SpectraScoreParams {
    /// Build the parameters.
    ///
    /// ### Params
    ///
    /// * `n_top_genes` - Top genes returned per programme.
    /// * `gene_block` - Genes per block, at least 1.
    ///
    /// ### Returns
    ///
    /// The parameter set. Nothing is validated here; [spectra_score] checks it.
    pub fn new(n_top_genes: usize, gene_block: usize) -> Self {
        Self {
            n_top_genes,
            gene_block,
        }
    }
}

impl Default for SpectraScoreParams {
    /// The default parameters: 100 top genes, 1,024 genes per block.
    ///
    /// ### Returns
    ///
    /// The defaults.
    fn default() -> Self {
        Self {
            n_top_genes: DEFAULT_N_TOP_GENES,
            gene_block: DEFAULT_GENE_BLOCK,
        }
    }
}

////////////
// Result //
////////////

/// Gene scores and TPM spectra of the programmes of one NMF fit.
#[derive(Clone, Debug)]
pub struct ProgramScores {
    /// Gene score, `genes x k`. The coefficient of the gene's z-scored TPM in an
    /// OLS regression on the raw usages, without intercept. 0 for genes below the
    /// standard deviation floor.
    pub score: Mat<f64>,
    /// TPM spectra, `genes x k`. Exact NNLS of the TPM on the row-normalised
    /// usages, so a programme that does not use a gene has an exact zero.
    pub tpm: Mat<f64>,
    /// Mean TPM of every gene over the kept cells.
    pub gene_mean: Vec<f64>,
    /// Population standard deviation (ddof 0) of the TPM of every gene.
    pub gene_sd: Vec<f64>,
    /// Per programme, the indices of the `n_top_genes` highest scores, best first.
    pub top_genes: Vec<Vec<usize>>,
    /// Genes below the standard deviation floor, which were scored 0.
    pub n_low_sd_genes: usize,
    /// Rank of the `k x k` usage Gram matrix. Below `k` when a programme has no
    /// usage or two programmes are collinear; the score then uses the minimum
    /// norm solution, as `numpy.linalg.lstsq` does.
    pub usage_rank: usize,
}

/// What one gene contributes to [ProgramScores].
struct GeneFit {
    /// Mean TPM.
    mean: f64,
    /// Population standard deviation of the TPM.
    sd: f64,
    /// Score per programme.
    score: Vec<f64>,
    /// TPM spectrum per programme.
    tpm: Vec<f64>,
}

/////////////
// Helpers //
/////////////

/// Pseudo-inverse of a symmetric positive semi-definite matrix.
///
/// Eigenvalues at or below `eps * k * largest` count as zero, the rule of
/// `numpy.linalg.lstsq` with `rcond=None`. faer has no pseudo-inverse.
///
/// ### Params
///
/// * `gram` - Symmetric `k x k` matrix.
///
/// ### Returns
///
/// The pseudo-inverse and the number of eigenvalues kept.
fn symmetric_pinv(gram: MatRef<f64>) -> Result<(Mat<f64>, usize), ScErrors> {
    let k = gram.nrows();
    let eig = gram
        .self_adjoint_eigen(Side::Lower)
        .map_err(|_| CoreErrors::FaerEigenError)?;
    let u = eig.U();
    let s = eig.S();
    let largest = (0..k).map(|i| s[i]).fold(0.0_f64, f64::max);
    let cutoff = f64::EPSILON * k as f64 * largest;

    let mut pinv = Mat::<f64>::zeros(k, k);
    let mut rank = 0;
    for e in 0..k {
        if s[e] > cutoff {
            rank += 1;
            let inv = 1.0 / s[e];
            for i in 0..k {
                for j in 0..k {
                    pinv[(i, j)] += u[(i, e)] * u[(j, e)] * inv;
                }
            }
        }
    }
    Ok((pinv, rank))
}

/// Indices of the `n` largest values, best first.
///
/// ### Params
///
/// * `values` - Scores.
/// * `n` - How many to keep, clamped to the length.
///
/// ### Returns
///
/// Indices into `values`; ties break towards the lower index.
fn top_n(values: &[f64], n: usize) -> Vec<usize> {
    let n = n.min(values.len());
    let by_value = |a: &usize, b: &usize| values[*b].total_cmp(&values[*a]).then(a.cmp(b));
    let mut idx: Vec<usize> = (0..values.len()).collect();
    if n > 0 && n < idx.len() {
        idx.select_nth_unstable_by(n - 1, by_value);
    }
    idx.truncate(n);
    idx.sort_by(by_value);
    idx
}

/// Gram matrix `A' A` of a row-major `n x k` buffer.
///
/// ### Params
///
/// * `rows` - Row-major `n x k` values.
/// * `k` - Number of columns.
///
/// ### Returns
///
/// The `k x k` Gram matrix.
fn gram_of_rows(rows: &[f64], k: usize) -> Mat<f64> {
    let a = MatRef::from_row_major_slice(rows, rows.len() / k, k);
    a.transpose() * a
}

///////////////////
// spectra_score //
///////////////////

/// Gene scores and TPM spectra of NMF programmes, as cNMF reports them.
///
/// For every gene of the store, over the kept cells:
///
/// * the TPM is `count / library size * 1e6`, the library size being the total
///   over all genes;
/// * the gene score is the coefficient of the gene's z-scored TPM in the OLS
///   regression on the raw usages, without intercept. All `k` programmes are
///   fitted jointly, and a rank-deficient Gram matrix (a programme nobody uses)
///   takes the minimum norm solution;
/// * the TPM spectrum is the exact NNLS of the gene's TPM on the row-normalised
///   usages.
///
/// The genes are read in blocks from a gene-major store and each gene is
/// reduced independently, so the result does not depend on the block size and
/// the counts are never densified. The cross products `U'T` and `U~'T` are
/// accumulated over the stored entries only, the z-scoring is applied
/// afterwards through `U'Z = (U'T - sum(U) * mean) / sd`.
///
/// ### Params
///
/// * `gene_reader` - Reader over the gene-major file.
/// * `cell_reader` - Reader over the cell-major file, used for the library
///   sizes, which a gene-major reader cannot give.
/// * `cell_indices` - The cells the usages belong to, in the order of the
///   columns of `usage`.
/// * `usage` - Raw usages, `k x n_cells`, non-negative (the `h` of an NMF fit).
/// * `params` - Optional [SpectraScoreParams].
///
/// ### Returns
///
/// The [ProgramScores], or an error for a shape that does not line up, a
/// negative or non-finite usage, or a failed read.
///
/// ### References
///
/// Kotliar et al., eLife, 2019 (cNMF).
pub fn spectra_score<G, C>(
    gene_reader: &G,
    cell_reader: &C,
    cell_indices: &[usize],
    usage: MatRef<f64>,
    params: Option<SpectraScoreParams>,
) -> Result<ProgramScores, ScErrors>
where
    G: SingleCellReading,
    C: SingleCellReading,
{
    let params = params.unwrap_or_default();
    let k = usage.nrows();
    let n = cell_indices.len();

    let invalid = |msg: String| ScErrors::from(CoreErrors::InvalidArgument(msg));
    if k == 0 || n == 0 {
        return Err(invalid(
            "usage needs at least one programme and cell".into(),
        ));
    }
    if usage.ncols() != n {
        return Err(invalid(format!(
            "usage has {} columns but {} cells were given",
            usage.ncols(),
            n
        )));
    }
    if params.gene_block == 0 {
        return Err(invalid("gene_block must be at least 1".into()));
    }
    if (0..n).any(|i| (0..k).any(|r| !(usage[(r, i)] >= 0.0 && usage[(r, i)].is_finite()))) {
        return Err(invalid("usage must be finite and non-negative".into()));
    }

    // cell-major copies, so the k values of one cell are contiguous per entry
    let mut raw = vec![0.0_f64; n * k];
    let mut normalised = vec![0.0_f64; n * k];
    for i in 0..n {
        let total: f64 = (0..k).map(|r| usage[(r, i)]).sum();
        for r in 0..k {
            raw[i * k + r] = usage[(r, i)];
            if total > 0.0 {
                normalised[i * k + r] = usage[(r, i)] / total;
            }
        }
    }
    let usage_sum: Vec<f64> = (0..k)
        .map(|r| (0..n).map(|i| raw[i * k + r]).sum())
        .collect();

    let (pinv, usage_rank) = symmetric_pinv(gram_of_rows(&raw, k).as_ref())?;
    let gram_norm = gram_of_rows(&normalised, k);

    let library: Vec<f64> = cell_reader
        .read_cell_library_sizes(cell_indices)?
        .into_iter()
        .map(|l| l as f64)
        .collect();
    let cell_set: IndexSet<u32> = cell_indices.iter().map(|&c| c as u32).collect();
    let n_genes = gene_reader.dims().total_genes;
    let all_genes: Vec<usize> = (0..n_genes).collect();

    let mut score = Mat::<f64>::zeros(n_genes, k);
    let mut tpm = Mat::<f64>::zeros(n_genes, k);
    let mut gene_mean = Vec::with_capacity(n_genes);
    let mut gene_sd = Vec::with_capacity(n_genes);
    let mut n_low_sd_genes = 0;
    let nf = n as f64;

    for genes in all_genes.chunks(params.gene_block) {
        let csc: CompressedSparseData2<f32> =
            gene_reader.read_genes_sparse(genes, Some(&cell_set), &DataLayerReturn::Raw)?;

        let fits: Vec<Result<GeneFit, ScErrors>> = (0..genes.len())
            .into_par_iter()
            .map(|j| {
                let range = csc.indptr[j] as usize..csc.indptr[j + 1] as usize;
                let tpm_of = |p: usize| {
                    let lib = library[csc.indices[p] as usize];
                    if lib > 0.0 {
                        csc.data[p] as f64 / lib * TPM_SCALE
                    } else {
                        0.0
                    }
                };

                let mean = range.clone().map(tpm_of).sum::<f64>() / nf;
                let stored = range.len() as f64;
                let ss = range
                    .clone()
                    .map(|p| (tpm_of(p) - mean).powi(2))
                    .sum::<f64>()
                    + (nf - stored) * mean * mean;
                let sd = (ss / nf).sqrt();

                // U'T and U~'T over the stored entries
                let mut ut = vec![0.0_f64; k];
                let mut un = vec![0.0_f64; k];
                for p in range {
                    let i = csc.indices[p] as usize;
                    let t = tpm_of(p);
                    for r in 0..k {
                        ut[r] += raw[i * k + r] * t;
                        un[r] += normalised[i * k + r] * t;
                    }
                }

                let mut gene_score = vec![0.0_f64; k];
                if sd >= SD_FLOOR {
                    let uz: Vec<f64> = (0..k).map(|r| (ut[r] - usage_sum[r] * mean) / sd).collect();
                    for (a, s) in gene_score.iter_mut().enumerate() {
                        *s = (0..k).map(|b| pinv[(a, b)] * uz[b]).sum();
                    }
                }

                let gene_tpm = if un.iter().any(|&v| v > 0.0) {
                    nnls_gram(gram_norm.as_ref(), &un, None).map_err(ScErrors::from)?
                } else {
                    vec![0.0_f64; k]
                };

                Ok(GeneFit {
                    mean,
                    sd,
                    score: gene_score,
                    tpm: gene_tpm,
                })
            })
            .collect();

        for (j, fit) in fits.into_iter().enumerate() {
            let fit = fit?;
            let g = genes[j];
            if fit.sd < SD_FLOOR {
                n_low_sd_genes += 1;
            }
            gene_mean.push(fit.mean);
            gene_sd.push(fit.sd);
            for r in 0..k {
                score[(g, r)] = fit.score[r];
                tpm[(g, r)] = fit.tpm[r];
            }
        }
    }

    let top_genes = (0..k)
        .map(|r| {
            let column: Vec<f64> = (0..n_genes).map(|g| score[(g, r)]).collect();
            top_n(&column, params.n_top_genes)
        })
        .collect();

    Ok(ProgramScores {
        score,
        tpm,
        gene_mean,
        gene_sd,
        top_genes,
        n_low_sd_genes,
        usage_rank,
    })
}

//////////////////////
// refit_usage_tpm  //
//////////////////////

/// Refit the usages on the standardised TPM of the NMF genes, as cNMF's last step.
///
/// cNMF finishes by solving, for every cell, the non-negative least squares
/// problem of its TPM over the highly variable genes, each divided by its
/// standard deviation, on the TPM spectra divided by the same deviation. The
/// data are scaled with the sample standard deviation (ddof 1, as `scanpy`
/// does) and the spectra with the population one (ddof 0, as cNMF's TPM
/// statistics do). That mix is kept, so the result matches cNMF; it only
/// rescales the usages by `sqrt(n / (n - 1))`.
///
/// The `k x k` Gram matrix of the scaled spectra is shared by all cells, so
/// each cell costs one exact [nnls_gram] on its own `k` cross products, which
/// are accumulated from the stored entries of the genes only.
///
/// ### Params
///
/// * `gene_reader` - Reader over the gene-major file.
/// * `cell_reader` - Reader over the cell-major file, for the library sizes.
/// * `cell_indices` - The cells, in the order of the returned columns. Must be
///   the cells `scores` was computed on.
/// * `hvg_indices` - The genes the NMF was fitted on.
/// * `scores` - The [ProgramScores] holding the TPM spectra and gene statistics.
///
/// ### Returns
///
/// The refitted raw usages, `k x n_cells`, or an error. Genes with a standard
/// deviation below the floor are left out of the fit.
pub fn refit_usage_tpm<G, C>(
    gene_reader: &G,
    cell_reader: &C,
    cell_indices: &[usize],
    hvg_indices: &[usize],
    scores: &ProgramScores,
) -> Result<Mat<f64>, ScErrors>
where
    G: SingleCellReading,
    C: SingleCellReading,
{
    let k = scores.tpm.ncols();
    let n = cell_indices.len();
    let invalid = |msg: String| ScErrors::from(CoreErrors::InvalidArgument(msg));
    if n < 2 {
        return Err(invalid("the usage refit needs at least two cells".into()));
    }
    if let Some(&g) = hvg_indices.iter().find(|&&g| g >= scores.tpm.nrows()) {
        return Err(invalid(format!("gene index {g} is out of range")));
    }

    let library: Vec<f64> = cell_reader
        .read_cell_library_sizes(cell_indices)?
        .into_iter()
        .map(|l| l as f64)
        .collect();
    let cell_set: IndexSet<u32> = cell_indices.iter().map(|&c| c as u32).collect();

    // spectra over the usable genes, divided by the population SD
    let usable: Vec<(usize, usize)> = hvg_indices
        .iter()
        .enumerate()
        .filter(|&(_, &g)| scores.gene_sd[g] >= SD_FLOOR)
        .map(|(pos, &g)| (pos, g))
        .collect();
    let mut spectra = Mat::<f64>::zeros(k, usable.len());
    for (col, &(_, g)) in usable.iter().enumerate() {
        for r in 0..k {
            spectra[(r, col)] = scores.tpm[(g, r)] / scores.gene_sd[g];
        }
    }
    let gram = &spectra * spectra.transpose();

    // data divided by the sample SD (ddof 1), as a cell-major CSR
    let csc: CompressedSparseData2<f32> =
        gene_reader.read_genes_sparse(hvg_indices, Some(&cell_set), &DataLayerReturn::Raw)?;
    let csr = csc.transform();
    let scale = (n as f64 / (n as f64 - 1.0)).sqrt();
    let mut col_of = vec![usize::MAX; hvg_indices.len()];
    for (col, &(pos, _)) in usable.iter().enumerate() {
        col_of[pos] = col;
    }

    let fits: Vec<Result<Vec<f64>, ScErrors>> = (0..n)
        .into_par_iter()
        .map(|i| {
            let mut rhs = vec![0.0_f64; k];
            for p in csr.indptr[i] as usize..csr.indptr[i + 1] as usize {
                let pos = csr.indices[p] as usize;
                let col = col_of[pos];
                if col == usize::MAX || library[i] <= 0.0 {
                    continue;
                }
                let g = hvg_indices[pos];
                let x = csr.data[p] as f64 / library[i] * TPM_SCALE / (scores.gene_sd[g] * scale);
                for r in 0..k {
                    rhs[r] += spectra[(r, col)] * x;
                }
            }
            if rhs.iter().any(|&v| v > 0.0) {
                nnls_gram(gram.as_ref(), &rhs, None).map_err(ScErrors::from)
            } else {
                Ok(vec![0.0; k])
            }
        })
        .collect();

    let mut usage = Mat::<f64>::zeros(k, n);
    for (i, fit) in fits.into_iter().enumerate() {
        for (r, v) in fit?.into_iter().enumerate() {
            usage[(r, i)] = v;
        }
    }
    Ok(usage)
}

///////////
// Tests //
///////////

#[cfg(test)]
mod tests {
    use super::*;
    use approx::assert_relative_eq;
    use bixverse_sc_data::store::in_memory::InMemoryCounts;

    /// A deterministic sparse count matrix, stored both ways.
    ///
    /// Genes `0..5` follow programme 0, genes `5..10` programme 1 and the rest
    /// is background, so the planted structure is recoverable.
    struct Fixture {
        /// Gene-major counts.
        csc: CompressedSparseData2<u32, f32>,
        /// Cell-major counts.
        csr: CompressedSparseData2<u32, f32>,
        /// Dense `cells x genes` counts.
        dense: Vec<Vec<f64>>,
        /// Raw usages, `2 x cells`.
        usage: Mat<f64>,
    }

    impl Fixture {
        /// The usages of the first `n` cells.
        fn usage_of(&self, n: usize) -> Mat<f64> {
            Mat::from_fn(2, n, |r, c| self.usage[(r, c)])
        }
    }

    fn fixture(n_cells: usize, n_genes: usize) -> Fixture {
        let mut state = 12345_u64;
        let mut next = move || {
            state = state
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            ((state >> 33) as f64) / (1u64 << 31) as f64
        };

        let usage = Mat::from_fn(2, n_cells, |r, c| {
            let wave = if (c + r) % 3 == 0 { 0.0 } else { 1.0 };
            wave * (1.0 + ((c * 7 + r * 3) % 5) as f64)
        });

        let mut dense = vec![vec![0.0_f64; n_genes]; n_cells];
        for (c, row) in dense.iter_mut().enumerate() {
            for (g, cell) in row.iter_mut().enumerate() {
                let rate = match g {
                    0..5 => 0.4 + 2.0 * usage[(0, c)],
                    5..10 => 0.4 + 2.0 * usage[(1, c)],
                    _ => 0.3,
                };
                // thin, so the matrix is sparse
                if next() < (rate / 6.0).min(0.9) {
                    *cell = (1.0 + (next() * 4.0).floor()).max(1.0);
                }
            }
        }

        let mut data = Vec::new();
        let mut indices = Vec::new();
        let mut indptr = vec![0_u64];
        for g in 0..n_genes {
            for (c, row) in dense.iter().enumerate() {
                if row[g] > 0.0 {
                    data.push(row[g] as u32);
                    indices.push(c as u32);
                }
            }
            indptr.push(indices.len() as u64);
        }
        let norm: Vec<f32> = data.iter().map(|&v| v as f32).collect();
        let csc = CompressedSparseData2::new_csc(
            &data,
            &indices,
            &indptr,
            Some(&norm),
            (n_cells, n_genes),
        );
        let csr = csc.transform();
        Fixture {
            csc,
            csr,
            dense,
            usage,
        }
    }

    /// Dense reference: normal equations on the z-scored TPM, written out
    /// directly with no streaming and no pseudo-inverse shortcut.
    fn reference(
        fx: &Fixture,
        cells: &[usize],
        usage: &Mat<f64>,
    ) -> (Mat<f64>, Vec<f64>, Vec<f64>) {
        let n = cells.len();
        let k = usage.nrows();
        let n_genes = fx.dense[0].len();
        let lib: Vec<f64> = cells.iter().map(|&c| fx.dense[c].iter().sum()).collect();

        let mut utu = Mat::<f64>::zeros(k, k);
        for a in 0..k {
            for b in 0..k {
                utu[(a, b)] = (0..n).map(|i| usage[(a, i)] * usage[(b, i)]).sum();
            }
        }
        let (pinv, _) = symmetric_pinv(utu.as_ref()).unwrap();

        let mut score = Mat::<f64>::zeros(n_genes, k);
        let mut means = vec![0.0; n_genes];
        let mut sds = vec![0.0; n_genes];
        for g in 0..n_genes {
            let t: Vec<f64> = (0..n)
                .map(|i| fx.dense[cells[i]][g] / lib[i] * 1e6)
                .collect();
            let mean = t.iter().sum::<f64>() / n as f64;
            let sd = (t.iter().map(|v| (v - mean).powi(2)).sum::<f64>() / n as f64).sqrt();
            means[g] = mean;
            sds[g] = sd;
            if sd < SD_FLOOR {
                continue;
            }
            let uz: Vec<f64> = (0..k)
                .map(|a| (0..n).map(|i| usage[(a, i)] * (t[i] - mean) / sd).sum())
                .collect();
            for a in 0..k {
                score[(g, a)] = (0..k).map(|b| pinv[(a, b)] * uz[b]).sum();
            }
        }
        (score, means, sds)
    }

    fn run(fx: &Fixture, cells: &[usize], usage: &Mat<f64>, block: usize) -> ProgramScores {
        let genes = InMemoryCounts::from_sparse(&fx.csc, None).unwrap();
        let cells_rd = InMemoryCounts::from_sparse(&fx.csr, None).unwrap();
        spectra_score(
            &genes.genes(),
            &cells_rd.cells(),
            cells,
            usage.as_ref(),
            Some(SpectraScoreParams::new(5, block)),
        )
        .unwrap()
    }

    /// The streamed result equals the dense normal-equation reference, for a
    /// subset of cells given out of order.
    #[test]
    fn test_scores_match_dense_reference_on_unsorted_subset() {
        let fx = fixture(40, 30);
        let cells: Vec<usize> = vec![31, 2, 17, 5, 38, 9, 22, 1, 13, 27, 34, 6, 20, 11, 36, 3];
        let usage = Mat::from_fn(2, cells.len(), |r, i| fx.usage[(r, cells[i])]);

        let got = run(&fx, &cells, &usage, 7);
        let (score, mean, sd) = reference(&fx, &cells, &usage);

        for g in 0..30 {
            assert_relative_eq!(
                got.gene_mean[g],
                mean[g],
                max_relative = 1e-9,
                epsilon = 1e-9
            );
            assert_relative_eq!(got.gene_sd[g], sd[g], max_relative = 1e-9, epsilon = 1e-9);
            for r in 0..2 {
                assert_relative_eq!(
                    got.score[(g, r)],
                    score[(g, r)],
                    max_relative = 1e-8,
                    epsilon = 1e-10
                );
            }
        }
    }

    /// Each gene is reduced on its own, so the block size cannot matter.
    #[test]
    fn test_block_size_does_not_change_the_result() {
        let fx = fixture(40, 30);
        let cells: Vec<usize> = (0..40).collect();
        let a = run(&fx, &cells, &fx.usage, 1);
        let b = run(&fx, &cells, &fx.usage, 30);
        assert_eq!(a.score, b.score);
        assert_eq!(a.tpm, b.tpm);
    }

    /// The TPM spectra satisfy the NNLS optimality (KKT) conditions: no
    /// negative entry, a vanishing gradient on the support and a non-positive
    /// one off it.
    #[test]
    fn test_tpm_spectra_satisfy_kkt() {
        let fx = fixture(40, 30);
        let cells: Vec<usize> = (0..40).collect();
        let got = run(&fx, &cells, &fx.usage, 8);

        let n = 40;
        let lib: Vec<f64> = (0..n).map(|c| fx.dense[c].iter().sum()).collect();
        let norm = |r: usize, i: usize| {
            fx.usage[(r, i)] / (fx.usage[(0, i)] + fx.usage[(1, i)]).max(f64::MIN_POSITIVE)
        };
        for g in 0..30 {
            let t: Vec<f64> = (0..n).map(|i| fx.dense[i][g] / lib[i] * 1e6).collect();
            let s = [got.tpm[(g, 0)], got.tpm[(g, 1)]];
            for r in 0..2 {
                assert!(s[r] >= 0.0);
                // gradient of the half squared error, negated
                let grad: f64 = (0..n)
                    .map(|i| {
                        let fit = norm(0, i) * s[0] + norm(1, i) * s[1];
                        norm(r, i) * (t[i] - fit)
                    })
                    .sum();
                let scale = 1e-6 * (1.0 + t.iter().sum::<f64>());
                if s[r] > 0.0 {
                    assert!(grad.abs() < scale, "gene {g} programme {r}: {grad}");
                } else {
                    assert!(grad < scale, "gene {g} programme {r}: {grad}");
                }
            }
        }
    }

    /// The planted genes top their programme.
    #[test]
    fn test_planted_genes_are_the_top_genes() {
        let fx = fixture(200, 40);
        let cells: Vec<usize> = (0..200).collect();
        let got = run(&fx, &cells, &fx.usage, 16);
        for (programme, planted) in [(0, 0..5), (1, 5..10)] {
            let hits = got.top_genes[programme]
                .iter()
                .filter(|&&g| planted.contains(&g))
                .count();
            assert!(hits >= 4, "programme {programme} found {hits} of 5");
        }
    }

    /// A programme nobody uses scores 0 everywhere, a cell with no usage adds
    /// nothing, and nothing is NaN.
    #[test]
    fn test_dead_programme_and_zero_usage_cell_stay_finite() {
        let fx = fixture(40, 30);
        let cells: Vec<usize> = (0..40).collect();
        let usage = Mat::from_fn(3, 40, |r, i| match r {
            0 => fx.usage[(0, i)],
            1 => {
                if i == 4 {
                    0.0
                } else {
                    fx.usage[(1, i)]
                }
            }
            _ => 0.0,
        });
        let got = run(&fx, &cells, &usage, 10);
        assert_eq!(got.usage_rank, 2);
        for g in 0..30 {
            assert_eq!(got.score[(g, 2)], 0.0);
            assert_eq!(got.tpm[(g, 2)], 0.0);
            for r in 0..3 {
                assert!(got.score[(g, r)].is_finite() && got.tpm[(g, r)].is_finite());
            }
        }
    }

    /// A constant gene is below the floor, scored 0 and counted.
    #[test]
    fn test_constant_or_empty_genes_are_counted_and_scored_zero() {
        let fx = fixture(40, 30);
        // a few cells only, so some genes have no counts at all
        let few: Vec<usize> = (0..10).collect();
        let usage = Mat::from_fn(2, few.len(), |r, i| fx.usage[(r, few[i])] + 0.1);
        let got = run(&fx, &few, &usage, 10);
        for g in 0..30 {
            if got.gene_sd[g] < SD_FLOOR {
                assert_eq!(got.score[(g, 0)], 0.0);
                assert_eq!(got.score[(g, 1)], 0.0);
            }
        }
        let n_floor = (0..30).filter(|&g| got.gene_sd[g] < SD_FLOOR).count();
        assert!(n_floor > 0, "fixture has no gene below the floor");
        assert_eq!(got.n_low_sd_genes, n_floor);
    }

    /// The refit satisfies the NNLS optimality conditions on its own
    /// standardised problem, and a cell without counts gets zero usage.
    #[test]
    fn test_usage_refit_satisfies_kkt() {
        let fx = fixture(60, 30);
        let cells: Vec<usize> = (0..60).collect();
        let scores = run(&fx, &cells, &fx.usage_of(60), 8);
        let genes = InMemoryCounts::from_sparse(&fx.csc, None).unwrap();
        let cells_rd = InMemoryCounts::from_sparse(&fx.csr, None).unwrap();
        let hvg: Vec<usize> = (0..20).collect();
        let usage =
            refit_usage_tpm(&genes.genes(), &cells_rd.cells(), &cells, &hvg, &scores).unwrap();

        let n = 60.0_f64;
        let scale = (n / (n - 1.0)).sqrt();
        for i in 0..60 {
            let lib: f64 = fx.dense[i].iter().sum();
            let u: Vec<f64> = (0..2).map(|r| usage[(r, i)]).collect();
            for r in 0..2 {
                assert!(u[r] >= 0.0);
                let grad: f64 = hvg
                    .iter()
                    .filter(|&&g| scores.gene_sd[g] >= SD_FLOOR)
                    .map(|&g| {
                        let x = fx.dense[i][g] / lib * 1e6 / (scores.gene_sd[g] * scale);
                        let s: Vec<f64> = (0..2)
                            .map(|q| scores.tpm[(g, q)] / scores.gene_sd[g])
                            .collect();
                        s[r] * (x - (s[0] * u[0] + s[1] * u[1]))
                    })
                    .sum();
                if u[r] > 0.0 {
                    assert!(grad.abs() < 1e-6, "cell {i} programme {r}: {grad}");
                } else {
                    assert!(grad < 1e-6, "cell {i} programme {r}: {grad}");
                }
            }
        }
    }

    /// Bad input is refused rather than propagated.
    #[test]
    fn test_invalid_usage_is_refused() {
        let fx = fixture(40, 30);
        let genes = InMemoryCounts::from_sparse(&fx.csc, None).unwrap();
        let cells_rd = InMemoryCounts::from_sparse(&fx.csr, None).unwrap();
        let cells: Vec<usize> = (0..40).collect();

        let negative = Mat::from_fn(2, 40, |_, _| -1.0);
        let wrong_width = Mat::from_fn(2, 39, |_, _| 1.0);
        for usage in [negative, wrong_width] {
            let res = spectra_score(
                &genes.genes(),
                &cells_rd.cells(),
                &cells,
                usage.as_ref(),
                None,
            );
            assert!(res.is_err());
        }
    }
}
