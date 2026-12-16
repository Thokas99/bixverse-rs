//! Phase 2B pure functions against hdWGCNA 0.4.13 and WGCNA 1.74 (`dev/gen_module_programmes_fixtures.R`).
//!
//! Every case feeds R's own input matrices to the Rust function, so the comparison is exact up to the
//! arithmetic of the correlation and the sort, not up to a sampling gap.

use bixverse_methods::methods::module_programmes::*;
use faer::Mat;

#[allow(dead_code, clippy::excessive_precision)]
mod fx {
    include!("module_programmes_fixtures/mod.rs");
}

fn rowmajor(values: &[f64], ncols: usize) -> Mat<f64> {
    Mat::from_fn(values.len() / ncols, ncols, |i, j| values[i * ncols + j])
}

#[test]
fn test_kme_matches_corsparse() {
    let x = rowmajor(&fx::COR_X, fx::COR_GENES);
    let y = rowmajor(&fx::COR_Y, fx::COR_PROGS);
    let kme = kme_matrix(x.as_ref(), y.as_ref());
    assert_eq!((kme.nrows(), kme.ncols()), (fx::COR_GENES, fx::COR_PROGS));
    for g in 0..fx::COR_GENES {
        for p in 0..fx::COR_PROGS {
            let r = fx::COR_KME[g * fx::COR_PROGS + p];
            assert!((kme[(g, p)] - r).abs() < 1e-13, "gene {g} programme {p}");
        }
    }
}

#[test]
fn test_order_eigengenes_matches_order_mes() {
    let mut at = 0;
    let mut first = 0;
    for &p in &fx::ORDER_COLS {
        let x = rowmajor(&fx::ORDER_X[at..at + fx::ORDER_ROWS * p], p);
        let order = order_eigengenes(x.as_ref()).unwrap();
        assert_eq!(order, fx::ORDER_R[first..first + p], "{p} eigengenes");
        at += fx::ORDER_ROWS * p;
        first += p;
    }
}

fn reassign_input(labels: &[usize], kme: &[f64], n_cols: usize) -> (Vec<usize>, Mat<f64>) {
    (labels.to_vec(), rowmajor(kme, n_cols))
}

#[test]
fn test_reassign_matches_reassign_modules() {
    let (labels, kme) = reassign_input(&fx::REASSIGN_LABELS, &fx::REASSIGN_KME, 4);
    // Rows cover: grey stays, negative own to the best module, all negative to grey, own exactly
    // zero stays, a non-negative own never moves although another module is higher, and a best
    // non-grey kME of exactly zero is not negative.
    let after = reassign_modules(&labels, kme.as_ref()).unwrap();
    assert_eq!(after, fx::REASSIGN_AFTER);
    assert_ne!(after, labels, "the case must move genes");
}

#[test]
fn test_reassign_tie_goes_to_the_first_module() {
    // R's `sapply` returns a ragged list on a tie and `strsplit` then fails; Rust takes the first.
    let (labels, kme) = reassign_input(&fx::TIE_LABELS, &fx::TIE_KME, 4);
    assert_eq!(reassign_modules(&labels, kme.as_ref()).unwrap(), [2, 2]);
}

#[test]
fn test_reassign_rejects_misaligned_inputs() {
    let kme = Mat::<f64>::zeros(3, 3);
    assert!(reassign_modules(&[1, 1], kme.as_ref()).is_err());
    assert!(reassign_modules(&[1, 1, 3], kme.as_ref()).is_err());
}

#[test]
fn test_hubs_match_get_hub_genes() {
    let kme = rowmajor(&fx::HUB_KME_TABLE, 3);
    let hubs = hub_genes(&fx::HUB_LABELS, kme.as_ref(), 3).unwrap();
    // Module a has a three-way tie at the third place, so n_hubs = 3 returns five genes.
    assert_eq!(hubs.len(), fx::HUB_GENE.len());
    for (row, (gene, module, value)) in hubs.iter().enumerate() {
        assert_eq!(*gene, fx::HUB_GENE[row], "row {row}");
        assert_eq!(*module, fx::HUB_MODULE[row], "row {row}");
        assert_eq!(*value, fx::HUB_KME[row], "row {row}");
    }
}

#[test]
fn test_hubs_exclude_grey_even_with_high_grey_kme() {
    let kme = rowmajor(&fx::HUB_KME_TABLE, 3);
    let hubs = hub_genes(&fx::HUB_LABELS, kme.as_ref(), 3).unwrap();
    assert!(hubs.iter().all(|&(_, module, _)| module != 0));
}

#[test]
fn test_reset_module_names_matches_reset_module_names() {
    for (old, new) in fx::NAME_CASES {
        assert_eq!(reset_module_names(old, "M"), new, "{old:?}");
    }
}

#[test]
fn test_gene_sets_partition_the_gene_axis() {
    let sets = module_gene_sets(&[0, 2, 1, 2, 0, 3], 4);
    assert_eq!(sets, vec![vec![0, 4], vec![2], vec![1, 3], vec![5]]);
}
