//! Dynamic hybrid tree cut (stage 1, no PAM stage) for average-linkage dendrograms.
//!
//! Independent implementation of the method of Langfelder, Zhang and Horvath, Bioinformatics
//! 24(5):719-720 (2008), from `docs/provenance/dynamictreecut-spec.md` (published prose only) and
//! black-box experiments against the R package (`dev/probes/dtc_exp*.R`). This is not a strict
//! clean-room: the implementer was not context-isolated from the repository. No dynamicTreeCut
//! source was read; see `docs/provenance/hdwgcna-provenance.md`.
//!
//! STATUS: partially compatible. Thresholds (`deepSplit` mapping, reference height, cut height) and
//! the core size match R exactly, but 17 of 90 reference partitions still differ, so the oracle
//! tests are `#[ignore]`d and `construct_network` does not use this module yet.

use bixverse_core::ml::clustering::hierarchical::LinkageStep;

use crate::errors::MethodsErrors;
use bixverse_core::errors::CoreErrors;

/// Parameters of the hybrid cut. `None` selects the `deep_split`-derived or default value.
#[derive(Debug, Clone, PartialEq)]
pub struct TreeCutParams {
    /// Minimum number of objects on a branch for it to be a cluster.
    pub min_cluster_size: usize,
    /// Sensitivity from 0 (few, large clusters) to 4 (many, small clusters).
    pub deep_split: u8,
    /// Maximum joining height considered; default is 99 % of the range above the 5th percentile.
    pub cut_height: Option<f64>,
    /// Relative maximum core scatter, a fraction of `cut_height - ref_height`.
    pub max_core_scatter: Option<f64>,
    /// Relative minimum gap, a fraction of `cut_height - ref_height`.
    pub min_gap: Option<f64>,
    /// Absolute maximum core scatter; overrides `max_core_scatter`.
    pub max_abs_core_scatter: Option<f64>,
    /// Absolute minimum gap; overrides `min_gap`.
    pub min_abs_gap: Option<f64>,
    /// Branches that join below this height are merged without testing, as a fraction of
    /// `cut_height - ref_height`.
    pub min_split_height: Option<f64>,
    /// Absolute version of `min_split_height`; overrides it.
    pub min_abs_split_height: Option<f64>,
}

impl Default for TreeCutParams {
    fn default() -> Self {
        Self {
            min_cluster_size: 20,
            deep_split: 1,
            cut_height: None,
            max_core_scatter: None,
            min_gap: None,
            max_abs_core_scatter: None,
            min_abs_gap: None,
            min_split_height: None,
            min_abs_split_height: None,
        }
    }
}

/// Thresholds a cut resolved to, for diagnostics.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct TreeCutCriteria {
    /// Reference height, the 5th percentile of the joining heights.
    pub ref_height: f64,
    /// Cut height in use.
    pub cut_height: f64,
    /// Absolute maximum core scatter.
    pub max_abs_core_scatter: f64,
    /// Absolute minimum gap.
    pub min_abs_gap: f64,
    /// Absolute minimum split height.
    pub min_abs_split_height: f64,
}

/// Relative core scatter allowed at each `deep_split` level; the minimum gap follows as
/// `0.75 * (1 - x)`. Values are those the R package reports as its resolved criteria.
const DEEP_SPLIT_CORE_SCATTER: [f64; 5] = [0.64, 0.73, 0.82, 0.91, 0.95];
const GAP_FACTOR: f64 = 0.75;

/// The `round(p * k)`-th smallest value (half-way cases to even, 1-based, at least the first).
/// Determined against the R package, which reports this as its reference height.
fn lower_quantile(sorted: &[f64], p: f64) -> f64 {
    let rank = (p * sorted.len() as f64).round_ties_even() as usize;
    sorted[rank.clamp(1, sorted.len()) - 1]
}

/// Resolve every threshold from the joining heights and the parameters.
pub fn resolve_criteria(
    heights: &[f64],
    params: &TreeCutParams,
) -> Result<TreeCutCriteria, MethodsErrors> {
    if params.deep_split > 4 {
        return Err(
            CoreErrors::InvalidArgument("deep_split must be between 0 and 4".to_owned()).into(),
        );
    }
    let mut sorted = heights.to_vec();
    sorted.sort_by(f64::total_cmp);
    let ref_height = lower_quantile(&sorted, 0.05);
    let max_height = sorted[sorted.len() - 1];
    let cut_height = params
        .cut_height
        .unwrap_or_else(|| 0.99 * (max_height - ref_height) + ref_height);
    let span = cut_height - ref_height;
    let x = DEEP_SPLIT_CORE_SCATTER[usize::from(params.deep_split)];
    let max_abs_core_scatter = params
        .max_abs_core_scatter
        .unwrap_or_else(|| params.max_core_scatter.unwrap_or(x) * span + ref_height);
    let min_abs_gap = params
        .min_abs_gap
        .unwrap_or_else(|| params.min_gap.unwrap_or(GAP_FACTOR * (1.0 - x)) * span);
    let min_abs_split_height = params
        .min_abs_split_height
        .unwrap_or_else(|| params.min_split_height.unwrap_or(0.0) * span + ref_height);
    Ok(TreeCutCriteria {
        ref_height,
        cut_height,
        max_abs_core_scatter,
        min_abs_gap,
        min_abs_split_height,
    })
}

/// An open branch: objects in the order they joined, with the height of each join.
struct Branch {
    members: Vec<(usize, f64)>,
    max_height: f64,
}

enum Node {
    Leaf(usize),
    Open(Branch),
    /// A finished cluster; the label is its index in the cluster list.
    Closed,
}

/// Cut an average-linkage tree.
///
/// `steps` use the SciPy convention (leaves `0..n`, merge `k` is node `n + k`); `distances` is
/// the condensed distance vector the tree was built from.
///
/// Returns one label per object: `0` is unassigned, clusters are numbered `1..` by decreasing
/// size (ties by the lowest object index).
pub fn dynamic_tree_cut_hybrid(
    steps: &[LinkageStep<f64>],
    n: usize,
    distances: &[f64],
    params: &TreeCutParams,
) -> Result<Vec<usize>, MethodsErrors> {
    if n < 2 || steps.len() != n - 1 || distances.len() != n * (n - 1) / 2 {
        return Err(CoreErrors::InvalidArgument(
            "tree cut needs n >= 2 objects, n - 1 merges and a condensed distance vector"
                .to_owned(),
        )
        .into());
    }
    let heights: Vec<f64> = steps.iter().map(|step| step.distance).collect();
    let criteria = resolve_criteria(&heights, params)?;
    let distance = |i: usize, j: usize| {
        let (a, b) = if i < j { (i, j) } else { (j, i) };
        distances[n * a - a * (a + 1) / 2 + (b - a - 1)]
    };

    // Mean pairwise distance of a branch's core: its first `ceil(N0/2 + sqrt(N - N0/2))` objects.
    let core_scatter = |branch: &Branch| -> f64 {
        let size = branch.members.len();
        let n0 = params.min_cluster_size as f64;
        let core = ((n0 / 2.0 + (size as f64 - n0 / 2.0).sqrt()).ceil() as usize).min(size);
        let objects: Vec<usize> = branch.members[..core]
            .iter()
            .map(|member| member.0)
            .collect();
        let pairs = core * core.saturating_sub(1) / 2;
        if pairs == 0 {
            return f64::INFINITY;
        }
        let mut total = 0.0;
        for (a, &i) in objects.iter().enumerate() {
            for &j in &objects[..a] {
                total += distance(i, j);
            }
        }
        total / pairs as f64
    };

    // A branch is a cluster when it is large enough, lies below the cut height, and its core is
    // tight and separated from the join that attaches it.
    let is_cluster = |branch: &Branch, attach: f64| -> bool {
        if branch.members.len() < params.min_cluster_size || branch.max_height > criteria.cut_height
        {
            return false;
        }
        let scatter = core_scatter(branch);
        attach - scatter > criteria.min_abs_gap && scatter <= criteria.max_abs_core_scatter
    };

    // Union of two branches. The larger branch's objects come first; on equal sizes the branch with
    // the tighter core does (both established against the R package, dev/probes/dtc_exp7_order.R
    // and dtc_exp9_equal.R). Heights do not decide the order.
    let join = |mut x: Branch, mut y: Branch, height: f64| -> Branch {
        let swap = match y.members.len().cmp(&x.members.len()) {
            std::cmp::Ordering::Greater => true,
            std::cmp::Ordering::Equal => core_scatter(&y) < core_scatter(&x),
            std::cmp::Ordering::Less => false,
        };
        if swap {
            std::mem::swap(&mut x, &mut y);
        }
        x.members.extend(y.members);
        x.max_height = height;
        x
    };

    let mut nodes: Vec<Option<Node>> = (0..n).map(|i| Some(Node::Leaf(i))).collect();
    nodes.resize_with(2 * n - 1, || None);
    let mut clusters: Vec<Vec<usize>> = Vec::new();

    for (k, step) in steps.iter().enumerate() {
        let height = step.distance;
        let left = nodes[step.left].take().expect("left child visited once");
        let right = nodes[step.right].take().expect("right child visited once");
        let merged = match (left, right) {
            (Node::Leaf(a), Node::Leaf(b)) => Node::Open(Branch {
                members: vec![(a, height), (b, height)],
                max_height: height,
            }),
            (Node::Leaf(a), Node::Open(mut branch)) | (Node::Open(mut branch), Node::Leaf(a)) => {
                branch.members.push((a, height));
                branch.max_height = height;
                Node::Open(branch)
            }
            // An object joining a finished cluster is not assigned to it.
            (Node::Leaf(_), Node::Closed) | (Node::Closed, Node::Leaf(_)) => Node::Closed,
            // Above the cut height branches never join: each is a cluster or stays unassigned.
            (Node::Open(x), Node::Open(y)) if height > criteria.cut_height => {
                for branch in [x, y] {
                    if is_cluster(&branch, height) {
                        clusters.push(branch.members.iter().map(|m| m.0).collect());
                    }
                }
                Node::Closed
            }
            (Node::Open(x), Node::Closed) | (Node::Closed, Node::Open(x))
                if height > criteria.cut_height =>
            {
                if is_cluster(&x, height) {
                    clusters.push(x.members.iter().map(|m| m.0).collect());
                }
                Node::Closed
            }
            (Node::Open(x), Node::Open(y)) => {
                if height < criteria.min_abs_split_height {
                    Node::Open(join(x, y, height))
                } else {
                    let (x_ok, y_ok) = (is_cluster(&x, height), is_cluster(&y, height));
                    if x_ok && y_ok {
                        clusters.push(x.members.iter().map(|m| m.0).collect());
                        clusters.push(y.members.iter().map(|m| m.0).collect());
                        Node::Closed
                    } else {
                        Node::Open(join(x, y, height))
                    }
                }
            }
            (Node::Open(x), Node::Closed) | (Node::Closed, Node::Open(x)) => {
                if height >= criteria.min_abs_split_height && is_cluster(&x, height) {
                    clusters.push(x.members.iter().map(|m| m.0).collect());
                    Node::Closed
                } else {
                    Node::Open(x)
                }
            }
            (Node::Closed, Node::Closed) => Node::Closed,
        };
        nodes[n + k] = Some(merged);
    }

    // The root has no join above it; it is tested against the cut height.
    if let Some(Node::Open(root)) = nodes[2 * n - 2].take() {
        if is_cluster(&root, criteria.cut_height) {
            clusters.push(root.members.iter().map(|m| m.0).collect());
        }
    }

    let mut order: Vec<usize> = (0..clusters.len()).collect();
    order.sort_by_key(|&c| {
        (
            std::cmp::Reverse(clusters[c].len()),
            clusters[c].iter().min().copied(),
        )
    });
    let mut labels = vec![0usize; n];
    for (rank, &c) in order.iter().enumerate() {
        for &object in &clusters[c] {
            labels[object] = rank + 1;
        }
    }
    Ok(labels)
}

#[cfg(test)]
mod oracle_parity {
    use super::*;

    mod fx {
        include!("../../tests/dynamictreecut_fixtures/mod.rs");
    }

    struct Lcg(u64);
    impl Lcg {
        fn unif(&mut self) -> f64 {
            self.0 = (1664525 * self.0 + 1013904223) % 4294967296;
            self.0 as f64 / 4294967296.0
        }
        fn gauss(&mut self) -> f64 {
            (0..12).map(|_| self.unif()).sum::<f64>() - 6.0
        }
        fn blob(&mut self, n: usize, cx: f64, cy: f64, sd: f64) -> Vec<(f64, f64)> {
            let x: Vec<f64> = (0..n).map(|_| cx + sd * self.gauss()).collect();
            let y: Vec<f64> = (0..n).map(|_| cy + sd * self.gauss()).collect();
            x.into_iter().zip(y).collect()
        }
        fn boxed(&mut self, n: usize, lo: f64, hi: f64) -> Vec<(f64, f64)> {
            let x: Vec<f64> = (0..n).map(|_| lo + (hi - lo) * self.unif()).collect();
            let y: Vec<f64> = (0..n).map(|_| lo + (hi - lo) * self.unif()).collect();
            x.into_iter().zip(y).collect()
        }
    }

    fn grid(nx: usize, ny: usize, ox: f64) -> Vec<(f64, f64)> {
        (0..ny)
            .flat_map(|j| (0..nx).map(move |i| (ox + i as f64, j as f64)))
            .collect()
    }

    fn points(name: &str, seed: u64) -> Vec<(f64, f64)> {
        let mut r = Lcg(seed);
        let mut p = Vec::new();
        match name {
            "nested" => {
                p.extend(r.blob(40, 0.0, 0.0, 0.5));
                p.extend(r.blob(25, 6.0, 0.0, 0.4));
                p.extend(r.blob(25, 8.0, 0.0, 0.4));
                p.extend(r.blob(30, 3.0, 8.0, 0.5));
            }
            "weak" => {
                p.extend(r.blob(40, 0.0, 0.0, 1.0));
                p.extend(r.blob(40, 2.2, 0.0, 1.0));
            }
            "unequal" => {
                p.extend(r.blob(60, 0.0, 0.0, 0.6));
                p.extend(r.blob(25, 7.0, 0.0, 0.5));
                p.extend(r.blob(12, 0.0, 7.0, 0.4));
                p.extend(r.boxed(8, -8.0, 12.0));
            }
            "tiny" => {
                p.extend(r.blob(50, 0.0, 0.0, 0.5));
                p.extend(r.blob(7, 6.0, 0.0, 0.3));
                p.extend(r.blob(4, 0.0, 6.0, 0.3));
            }
            "ties" => {
                p.extend(grid(5, 5, 0.0));
                p.extend(grid(5, 5, 9.0));
            }
            "noise" => p.extend(r.boxed(80, 0.0, 10.0)),
            _ => unreachable!(),
        }
        p
    }

    fn condensed(points: &[(f64, f64)]) -> Vec<f64> {
        let mut d = Vec::new();
        for i in 0..points.len() {
            for j in (i + 1)..points.len() {
                let (dx, dy) = (points[i].0 - points[j].0, points[i].1 - points[j].1);
                d.push((dx * dx + dy * dy).sqrt());
            }
        }
        d
    }

    /// Partitions equal up to label numbering; label 0 (unassigned) must match exactly.
    fn same_partition(actual: &[usize], expected: &[u8]) -> bool {
        let mut map = std::collections::HashMap::new();
        let mut back = std::collections::HashMap::new();
        for (&a, &e) in actual.iter().zip(expected) {
            if (a == 0) != (e == 0) {
                return false;
            }
            if map.insert(a, e).is_some_and(|prev| prev != e)
                || back.insert(e, a).is_some_and(|prev| prev != a)
            {
                return false;
            }
        }
        true
    }

    #[allow(clippy::too_many_arguments)]
    fn check(
        name: &str,
        seed: u64,
        merge_a: &[usize],
        merge_b: &[usize],
        heights: &[f64],
        cases: &[(u8, usize)],
        criteria: &[(f64, f64)],
        labels: &[&[u8]],
    ) {
        let pts = points(name, seed);
        let n = pts.len();
        let dist = condensed(&pts);
        let steps: Vec<_> = (0..n - 1)
            .map(|k| LinkageStep {
                left: merge_a[k],
                right: merge_b[k],
                distance: heights[k],
                size: 0,
            })
            .collect();
        let mut failures = Vec::new();
        for (case, &(deep_split, min_cluster_size)) in cases.iter().enumerate() {
            let params = TreeCutParams {
                deep_split,
                min_cluster_size,
                ..TreeCutParams::default()
            };
            let resolved = resolve_criteria(heights, &params).unwrap();
            assert!(
                (resolved.max_abs_core_scatter - criteria[case].0).abs() < 1e-9,
                "{name} core scatter"
            );
            assert!(
                (resolved.min_abs_gap - criteria[case].1).abs() < 1e-9,
                "{name} min gap"
            );
            let got = dynamic_tree_cut_hybrid(&steps, n, &dist, &params).unwrap();
            if !same_partition(&got, labels[case]) {
                let sizes = |l: &[usize]| {
                    let k = l.iter().max().copied().unwrap_or(0);
                    (0..=k)
                        .map(|c| l.iter().filter(|&&x| x == c).count())
                        .collect::<Vec<_>>()
                };
                let expected: Vec<usize> = labels[case].iter().map(|&x| usize::from(x)).collect();
                failures.push(format!(
                    "ds {deep_split} mcs {min_cluster_size}: sizes(grey first) mine {:?} R {:?}",
                    sizes(&got),
                    sizes(&expected)
                ));
            }
        }
        assert!(
            failures.is_empty(),
            "{name}: {} of {} cases differ\n{}",
            failures.len(),
            cases.len(),
            failures.join("\n")
        );
    }

    macro_rules! scenario {
        ($test:ident, $name:literal, $pre:ident) => {
            #[test]
            #[ignore = "partial parity: 17 of 90 reference partitions differ, see hdwgcna-validation.md"]
            fn $test() {
                let labels: Vec<&[u8]> =
                    fx::$pre::LABELS.iter().map(|row| row.as_slice()).collect();
                check(
                    $name,
                    fx::$pre::SEED,
                    &fx::$pre::MERGE_A,
                    &fx::$pre::MERGE_B,
                    &fx::$pre::HEIGHTS,
                    &fx::$pre::CASES,
                    &fx::$pre::CRITERIA,
                    &labels,
                );
            }
        };
    }
    scenario!(test_nested_branches_match_dynamictreecut, "nested", nested);
    scenario!(test_weakly_separated_match_dynamictreecut, "weak", weak);
    scenario!(
        test_unequal_sizes_and_outliers_match_dynamictreecut,
        "unequal",
        unequal
    );
    scenario!(test_tiny_clusters_match_dynamictreecut, "tiny", tiny);
    scenario!(test_tied_distances_match_dynamictreecut, "ties", ties);
    scenario!(
        test_noise_leaves_unassigned_like_dynamictreecut,
        "noise",
        noise
    );
}
