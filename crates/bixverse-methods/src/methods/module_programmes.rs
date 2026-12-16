//! Module (programme) characterisation from a gene partition: kME, eigengene order, reassignment,
//! naming and hub genes.
//!
//! Nothing here names hdWGCNA, a Seurat object or a store: the inputs are a label vector over a
//! local gene axis (`0` = grey, `k` = the k-th programme) and, where needed, a genes x programmes
//! kME matrix whose column 0 is grey. Any method that yields a partition (hdWGCNA, CoReMo, Hotspot,
//! cNMF) can use these functions.

use faer::{Mat, MatRef};

use crate::errors::MethodsErrors;

/// Module eigengene connectivity, the Pearson correlation of every gene with every eigengene.
///
/// ### Params
///
/// * `expr` - Samples x genes
/// * `eigengenes` - Samples x programmes
///
/// ### Returns
///
/// Genes x programmes; zero where either column is constant.
pub fn kme_matrix(expr: MatRef<'_, f64>, eigengenes: MatRef<'_, f64>) -> Mat<f64> {
    let n_samples = expr.nrows();
    let mut result = Mat::<f64>::zeros(expr.ncols(), eigengenes.ncols());
    let gene_statistics: Vec<_> = (0..expr.ncols())
        .map(|gene| column_statistics(n_samples, |sample| expr[(sample, gene)]))
        .collect();
    let eigengene_statistics: Vec<_> = (0..eigengenes.ncols())
        .map(|module| column_statistics(n_samples, |sample| eigengenes[(sample, module)]))
        .collect();

    for gene in 0..expr.ncols() {
        let (gene_mean, gene_norm) = gene_statistics[gene];
        for module in 0..eigengenes.ncols() {
            let (module_mean, module_norm) = eigengene_statistics[module];
            let covariance = (0..n_samples)
                .map(|sample| {
                    (expr[(sample, gene)] - gene_mean)
                        * (eigengenes[(sample, module)] - module_mean)
                })
                .sum::<f64>();
            let denominator = gene_norm * module_norm;
            result[(gene, module)] = if denominator == 0.0 {
                0.0
            } else {
                (covariance / denominator).clamp(-1.0, 1.0)
            };
        }
    }
    result
}

pub(crate) fn column_statistics(n_samples: usize, value: impl Fn(usize) -> f64) -> (f64, f64) {
    let mean = (0..n_samples).map(&value).sum::<f64>() / n_samples as f64;
    let norm = (0..n_samples)
        .map(|sample| {
            let centered = value(sample) - mean;
            centered * centered
        })
        .sum::<f64>()
        .sqrt();
    (mean, norm)
}

/// Column order of `orderMEs`: average linkage on `1 - cor` of the eigengenes, leaves in dendrogram
/// order. Every column is treated alike, as hdWGCNA's named columns never match WGCNA's `MEgrey`.
///
/// ### Params
///
/// * `eigengenes` - Samples x programmes
///
/// ### Returns
///
/// Column indices in the order `orderMEs` returns them.
pub fn order_eigengenes(eigengenes: MatRef<'_, f64>) -> Result<Vec<usize>, MethodsErrors> {
    let _ = eigengenes;
    unimplemented!("order_eigengenes")
}

/// `ReassignModules`: a gene whose kME to its own module is negative moves to the non-grey module
/// of highest kME, or to grey when every non-grey kME is negative. Grey genes never move and
/// nothing is recomputed. A tie for the highest kME goes to the first module (R errors).
///
/// ### Params
///
/// * `labels` - Programme of every gene, `0` = grey
/// * `kme` - Genes x (1 + programmes), column 0 grey
///
/// ### Returns
///
/// The new labels.
pub fn reassign_modules(
    labels: &[usize],
    kme: MatRef<'_, f64>,
) -> Result<Vec<usize>, MethodsErrors> {
    let _ = (labels, kme);
    unimplemented!("reassign_modules")
}

/// `GetHubGenes`: per non-grey module in order, the `n_hubs` genes of highest own-module kME, with
/// ties at the cut kept (`slice_max`), highest first and equal values in gene order.
///
/// ### Params
///
/// * `labels` - Programme of every gene, `0` = grey
/// * `kme` - Genes x (1 + programmes), column 0 grey
/// * `n_hubs` - Genes per module
///
/// ### Returns
///
/// `(gene, programme, kme)` rows in module order.
pub fn hub_genes(
    labels: &[usize],
    kme: MatRef<'_, f64>,
    n_hubs: usize,
) -> Result<Vec<(usize, usize, f64)>, MethodsErrors> {
    let _ = (labels, kme, n_hubs);
    unimplemented!("hub_genes")
}

/// `ResetModuleNames`: non-grey levels become `{prefix}1`, `{prefix}2`, ... in level order, grey
/// keeps its name and place.
///
/// ### Params
///
/// * `levels` - Current level names in level order
/// * `prefix` - New name prefix
///
/// ### Returns
///
/// The new level names.
pub fn reset_module_names(levels: &[&str], prefix: &str) -> Vec<String> {
    let _ = (levels, prefix);
    unimplemented!("reset_module_names")
}

/// Gene indices of every programme, grey (programme 0) first, in the form the gene-set scorers
/// (`calculate_aucell_metacells`, `calculate_module_scores_main`) take.
///
/// ### Params
///
/// * `labels` - Programme of every gene, `0` = grey
/// * `n_programmes` - Number of programmes including grey
///
/// ### Returns
///
/// `n_programmes` index lists.
pub fn module_gene_sets(labels: &[usize], n_programmes: usize) -> Vec<Vec<usize>> {
    let _ = (labels, n_programmes);
    unimplemented!("module_gene_sets")
}
