//! Single-cell module eigengenes and kME from a store: the parts of hdWGCNA's
//! `ModuleEigengenes` and `ModuleConnectivity` that read cells.
//!
//! Everything that only needs labels and a kME matrix is in
//! `bixverse_methods::methods::module_programmes`. Not covered: Harmony-corrected eigengenes
//! (`group.by.vars`) and `vars.to.regress`.

use faer::{Mat, MatRef};

use crate::prelude::*;

/// Module eigengenes of every cell, `ModuleEigengenes` without `group.by.vars`.
///
/// Per gene set the `data` layer (`ln(1 + x / total * target_size)`, the total over all genes) is
/// centred, scaled by the sample sd and clipped above at `scale_max` (Seurat `ScaleData`, no lower
/// clip), then the first principal component is taken without re-centring and multiplied by its
/// singular value. The sign is fixed by the correlation with the per-cell mean of the unscaled
/// data.
///
/// ### Params
///
/// * `reader` - Cell-major raw counts
/// * `gene_sets` - Gene indices of every programme, grey included; see `module_gene_sets`
/// * `target_size` - `scale.factor` of `NormalizeData`
/// * `scale_max` - `scale.max` of `ScaleData`, `10` by default in Seurat
///
/// ### Returns
///
/// Cells x programmes, in the order of `gene_sets`.
pub fn single_cell_module_eigengenes<S: SingleCellReading>(
    reader: &S,
    gene_sets: &[Vec<usize>],
    target_size: f64,
    scale_max: f64,
) -> Result<Mat<f64>, ScErrors> {
    let _ = (reader, gene_sets, target_size, scale_max);
    unimplemented!("single_cell_module_eigengenes")
}

/// Pearson correlation of the `data` layer of `genes` with every eigengene, in one sparse pass
/// over the cells (no cells x genes matrix is built).
///
/// ### Params
///
/// * `reader` - Cell-major raw counts
/// * `eigengenes` - Cells x programmes
/// * `genes` - Gene indices to return, in output row order
/// * `target_size` - `scale.factor` of `NormalizeData`
///
/// ### Returns
///
/// Genes x programmes; zero where the gene or the eigengene is constant.
pub fn kme_from_store<S: SingleCellReading>(
    reader: &S,
    eigengenes: MatRef<'_, f64>,
    genes: &[usize],
    target_size: f64,
) -> Result<Mat<f64>, ScErrors> {
    let _ = (reader, eigengenes, genes, target_size);
    unimplemented!("kme_from_store")
}
