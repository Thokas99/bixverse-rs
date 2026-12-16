//! Phase 2B on the planted-module toy: single-cell eigengenes, kME, reassignment, hubs and names
//! against hdWGCNA 0.4.13 (`dev/gen_hdwgcna_modules_fixtures.R`).
//!
//! The toy counts are rebuilt from the same LCG and the five forced edits are replayed
//! (`COUNTS_SUM` guards the replay). R's eigengenes are an irlba PC1; the fixture also carries an
//! exact SVD PC1 of the same scaled matrix, which the Rust eigengenes follow to rounding, so the
//! irlba gap is measured rather than assumed.

use bixverse_methods::methods::module_programmes::*;
use bixverse_sc::mc_generation::hdwgcna_modules::*;
use faer::Mat;

#[allow(dead_code, clippy::excessive_precision)]
mod fx {
    include!("hdwgcna_modules_fixtures/mod.rs");
}
#[path = "common/hdwgcna_toy.rs"]
mod toy;

const TARGET: f64 = 1e4;

fn edited_toy() -> toy::Toy {
    let base = toy::toy(15);
    let orig = base.dense();
    let mut counts = orig.clone();
    for (c, row) in counts.iter_mut().enumerate() {
        row[fx::CLIP_GENE] = if c == fx::CLIP_CELL {
            fx::CLIP_VALUE
        } else {
            0
        };
        row[fx::NEG1_GENE] =
            fx::CAP.saturating_sub(orig[c][fx::NEG1_ANTI]) + orig[c][fx::NEG1_PLUS];
        row[fx::NEG2_GENE] = fx::NEG2_ANTI
            .iter()
            .map(|&h| fx::CAP.saturating_sub(orig[c][h]))
            .sum();
        row[fx::LOW_GENE] = if c == fx::LOW_CELL { 0 } else { fx::LOW_LEVEL };
    }
    base.with_counts(&counts)
}

fn rowmajor(values: &[f64], ncols: usize) -> Mat<f64> {
    Mat::from_fn(values.len() / ncols, ncols, |i, j| values[i * ncols + j])
}

fn max_abs_diff(a: &Mat<f64>, b: &Mat<f64>) -> f64 {
    assert_eq!((a.nrows(), a.ncols()), (b.nrows(), b.ncols()));
    (0..a.nrows())
        .flat_map(|i| (0..a.ncols()).map(move |j| (a[(i, j)] - b[(i, j)]).abs()))
        .fold(0.0, f64::max)
}

fn max_abs(a: &Mat<f64>) -> f64 {
    (0..a.nrows())
        .flat_map(|i| (0..a.ncols()).map(move |j| a[(i, j)].abs()))
        .fold(0.0, f64::max)
}

fn eigengenes(scale_max: f64) -> Mat<f64> {
    let t = edited_toy();
    let sets = module_gene_sets(&fx::LABELS, fx::N_PROG);
    single_cell_module_eigengenes(&t.counts().cells(), &sets, TARGET, scale_max).unwrap()
}

#[test]
fn test_replayed_toy_matches_the_r_counts() {
    assert_eq!(edited_toy().counts_sum, fx::COUNTS_SUM);
}

#[test]
fn test_eigengenes_follow_the_exact_svd_of_the_scaled_block() {
    let me = eigengenes(fx::SCALE_MAX);
    let exact = rowmajor(&fx::ME_EXACT, fx::N_PROG);
    let rel = max_abs_diff(&me, &exact) / max_abs(&exact);
    assert!(rel < 1e-9, "relative gap to the exact SVD PC1: {rel:e}");
}

#[test]
fn test_eigengenes_agree_with_seurat_irlba_at_the_measured_gap() {
    let me = eigengenes(fx::SCALE_MAX);
    let irlba = rowmajor(&fx::ME_IRLBA, fx::N_PROG);
    let rel = max_abs_diff(&me, &irlba) / max_abs(&irlba);
    assert!(rel < 1e-9, "relative gap to Seurat: {rel:e}");
}

/// The lower side is covered by the exact-SVD test: one gene sits at z = -20, which Seurat leaves
/// unclipped, and a symmetric clip would move its eigengene by `LOWCLIP_EFFECT` (0.5).
#[test]
fn test_scale_max_clips_above() {
    let clipped = eigengenes(fx::SCALE_MAX);
    let unclipped = eigengenes(f64::INFINITY);
    // Programme 3 holds the clip gene: R's own effect of the clip on its eigengene.
    let effect = (0..clipped.nrows())
        .map(|i| (clipped[(i, 3)] - unclipped[(i, 3)]).abs())
        .fold(0.0, f64::max);
    assert!(
        (effect - fx::CLIP_EFFECT).abs() < 1e-8,
        "clip effect {effect}"
    );
}

#[test]
fn test_eigengene_order_matches_order_mes() {
    let me = rowmajor(&fx::ME_IRLBA, fx::N_PROG);
    assert_eq!(order_eigengenes(me.as_ref()).unwrap(), fx::ME_ORDER);
}

#[test]
fn test_kme_from_store_matches_module_connectivity() {
    let t = edited_toy();
    let me = rowmajor(&fx::ME_IRLBA, fx::N_PROG);
    let genes: Vec<usize> = (0..toy::N_GENES).collect();
    let kme = kme_from_store(&t.counts().cells(), me.as_ref(), &genes, TARGET).unwrap();
    let r = rowmajor(&fx::KME_PRE, fx::N_PROG);
    let worst = max_abs_diff(&kme, &r);
    assert!(worst < 1e-9, "kME gap {worst:e}");
}

/// Reassignment, hubs and names from R's own kME table: pinned exactly, no estimator in between.
#[test]
fn test_reassignment_hubs_and_names_follow_module_connectivity() {
    let kme = rowmajor(&fx::KME_PRE, fx::N_PROG);
    let after = reassign_modules(&fx::LABELS, kme.as_ref()).unwrap();
    assert_eq!(after, fx::LABELS_AFTER);
    assert_ne!(after, fx::LABELS, "the toy must move genes");
    assert!(after.contains(&0), "a gene must reach grey");

    // `GetHubGenes` reads the post-reassignment membership and the pre-reassignment kME.
    let hubs = hub_genes(&after, kme.as_ref(), 10).unwrap();
    assert_eq!(hubs.len(), fx::HUB_GENE.len());
    for (row, (gene, module, value)) in hubs.iter().enumerate() {
        assert_eq!(*gene, fx::HUB_GENE[row], "row {row}");
        assert_eq!(*module, fx::HUB_MODULE[row], "row {row}");
        assert_eq!(*value, fx::HUB_KME[row], "row {row}");
    }
    assert_eq!(reset_module_names(&fx::LEVELS, "M"), fx::LEVELS_NEW);
}
