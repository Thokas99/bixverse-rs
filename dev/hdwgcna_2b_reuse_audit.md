# hdWGCNA Phase 2B: reuse audit, divergences from R, validation

Scope: single cell module characterisation after network construction (eigengenes, `orderMEs`, kME,
`ReassignModules`, `ResetModuleNames`, `GetHubGenes`). Branch `feat/hdwgcna`, local commits only.
References: hdWGCNA 0.4.13, WGCNA 1.74, Seurat 6.0.1, R 4.6.2.

## Layout

| File | Contents | Knows about |
|---|---|---|
| `bixverse-methods/src/methods/module_programmes.rs` | `kme_matrix`, `order_eigengenes`, `reassign_modules`, `hub_genes`, `reset_module_names`, `module_gene_sets` | label vectors, kME matrices, plain slices. No hdWGCNA, Seurat, store or `HdWgcnaParams` |
| `bixverse-sc/src/mc_generation/hdwgcna_modules.rs` | `single_cell_module_eigengenes`, `kme_from_store` | `SingleCellReading` only |

A function is in `module_programmes.rs` if it takes labels, a kME matrix and plain slices, and in
`bixverse-sc` if it reads cells. Programme labels use `0` = grey and kME column 0 = grey; the caller
maps a method's own level order onto that (the tests and the example do, with grey in every position).

## What is reused, and what is not

| Existing | Used in 2B | Why |
|---|---|---|
| `core::base::cors_similarity::column_pairwise_cor` | `order_eigengenes` | Pearson of the eigengene columns |
| `ml::clustering::hierarchical::linkage` | `order_eigengenes` | average linkage, SciPy-compatible merge pairs; 2A's module merge already uses it |
| `kme_matrix` (2A, private) | moved to `module_programmes`, now `pub` | unchanged body; the dense reference and the right tool for metacell-sized inputs. Still serial |
| `SingleCellReading::read_cell_raw` | both single cell functions | one raw read per cell and pass; no new reader |
| `scale_matrix_col`, `dense_covariance_svd` | tests only, as the dense reference | contract mismatch: both need a dense cells x genes block per module, `scale_matrix_col` has an sd floor and no upper clip. The streaming code keeps the zeros implicit instead (see below) |
| `hdwgcna_prep::normalised_metacell_expression` | not used | averages groups of cells; 2B needs the per-cell `data` layer |
| `store::chunk::norm_value` | not used | public but `f32`; R's `data` layer is `f64` and the parity target is 1e-13 |
| `calculate_aucell_metacells`, `calculate_module_scores_main`, `Vision` | not called; `module_gene_sets` returns their gene-set type (`Vec<Vec<usize>>`) | discovered modules can be scored with no conversion layer. The indices address the labels' gene axis; map them to the store's axis first when that differs (the example does) |
| `fast_ranking` rank-sum, `dge_pathway_scores` | not used | module-level differential tests (DMEs) are not 2B |
| UCell, `InMemoryStore` developments | not on this branch | 2B depends on `SingleCellReading` only, so it should rebase cleanly; re-check when they land |

`ln_1p` is the platform one in `f64`, not `libm::log1p` as in `norm_value`: the platform value can
differ by one ulp between operating systems, far below every tolerance here, and these are transient
analysis results rather than a derived stored layer.

## New code and why it is necessary

- `order_eigengenes`, `reassign_modules`, `hub_genes`, `reset_module_names`: small, pure, nothing
  equivalent exists in the workspace (no `orderMEs`, no kME-driven membership change, no `slice_max`
  with ties).
- `module_gene_sets`: one pass, exact-capacity lists; the bridge from a label vector to the scorers.
- `single_cell_module_eigengenes`: Seurat `ScaleData` + PC1 without a cells x genes matrix. For a gene
  with mean m and sd s every zero entry has z0 = -m/s, which the upper clip cannot reach, so z = z0 +
  shift and only the non-zero entries have a shift. Z'Z is then a sparse accumulation plus rank-one
  corrections, the leading eigenvector of the genes x genes matrix gives `u1 d1 = Z v1` in a third
  pass. Cells are streamed three times (moments, cross-product, projections); memory is one
  genes x genes block per module and thread plus the cells x programmes output.
- `kme_from_store`: one sparse pass, `sum x e` with centred eigengenes; no cells x genes matrix.
  Takes the cell selection of `ModuleConnectivity(group.by, group_name)`.

## Candidates for a future `bixverse-enrich`

Nothing is created now.

- All of `module_programmes.rs`: it names no single cell type. `kme_matrix`, `reassign_modules`,
  `hub_genes`, `module_gene_sets` suit any method that yields a partition and a kME (hdWGCNA, CoReMo,
  Hotspot modules, cNMF programmes) and sit next to the gene-set scorers.
- `kme_from_store` and the eigengene kernel are generic over `SingleCellReading`; the eigengene part is
  hdWGCNA's scaling (upper clip 10) around a generic "first PC of a gene set". If UCell/AUCell are
  extended to take discovered programmes, `module_gene_sets` is the hand-off.
- Stays with hdWGCNA: the Seurat scaling constants and the level-name convention (`ResetModuleNames`).

## Deliberate divergences from R

1. **Tie for the highest kME in reassignment** goes to the lowest module index. R's `ReassignModules`
   fails there (`sapply` returns a ragged list, `strsplit` errors). Pinned by a test.
2. **No `length(levels) > 2` guard** in `reassign_modules`: it belongs to `ModuleConnectivity`, so the caller.
3. **`order_eigengenes` ignores `greyLast`**: hdWGCNA's columns carry module names, never `MEgrey`, so
   WGCNA's grey handling never triggers and every column takes part. A constant eigengene (no
   correlation; R's `orderMEs` stops with "NaN dissimilarity value") counts as uncorrelated with all others.
4. **Eigengene PC1 is the exact leading eigenvector** of Z'Z, not irlba. Measured against both (below).
5. **A constant gene** gets no scale (z = 0), as `ScaleData` does for an all-zero gene; a cell without
   counts counts as all zeros. An empty gene set yields a zero column. Overlapping or out-of-range
   gene sets are rejected.
6. **kME is 0** where the gene or the eigengene is constant (R's `corSparse` returns NaN there).
7. **Not ported: intramodular degree.** R zeroes the lower triangle of the adjacency before the row
   sums, so the result depends on gene order. Neither reproducing nor silently fixing it belongs in a
   port; hubs use kME, so nothing else needs it.
8. **Not ported: Harmony eigengenes (`group.by.vars`), `vars.to.regress`, UCell, colour names.**
9. **Single precision** is not used: R's `data` layer and every reference are `f64`.

Behaviour kept exactly: the clip is upper-only (`z > 10` set to 10, nothing below); sd uses `n - 1`;
reassignment uses a strict `< 0` test, never moves grey genes and recomputes nothing, so a gene moves
at most once; hubs keep ties at the cut (`slice_max`), exclude grey and read the post-reassignment
membership with the pre-reassignment kME.

## Leaf ordering and tie-breaking

`order_eigengenes` = columns in dendrogram leaf order of average linkage on `1 - cor`. At every
merge the child that is a single column comes first (two single columns: the lower index first),
otherwise the child formed by the earlier merge; this is the `hclust` / `fastcluster` convention and
the merge pairs from `linkage` (SciPy) are identical when no distances tie. Tied distances are
resolved as SciPy does, which is not guaranteed to match `fastcluster`; tied dendrograms are therefore
not covered by the R fixtures (3, 7 and 12 columns, no ties). Other deterministic rules: `hub_genes`
uses a stable sort, so equal kME stay in gene order; `reassign_modules` takes the first maximum.

## Validation

Toy (`dev/gen_hdwgcna_modules_fixtures.R`, `dev/gen_module_programmes_fixtures.R`, hdWGCNA 0.4.13):
five forced cases (a gene scaled above 10, a negative own kME that moves, an all-negative one that
goes to grey, a gene at z = -20 that Seurat leaves unclipped, grey in the middle) and crafted tables
for ties, boundaries and grey in every position. Every behaviour above has a mutation that fails at
least one test; the one exception, the explicit cell-range check, is an equivalent mutant because
the reader errors on an out-of-range cell too.

Dense reference (core's `scale_matrix_col`, `dense_covariance_svd`, `kme_matrix`) on degenerate input:
implicit zeros, an all-zero gene, a gene detected in one cell, an empty cell, an empty gene set,
genes outside every set, a target size other than 1e4, eigengenes on offsets of 1e4 and 1e8, a cell
subset in shuffled order, and the eigengene sign under gene shuffles.

Real subsets (`crates/bixverse-sc/examples/hdwgcna_zhou_modules.rs`, `dev/hdwgcna_phase2b_exact.R`),
nine distinct module sets (small and medium, the package's own run plus the reseeded runs; the
other `seed` directories reproduce seed 1 byte for byte and are not counted):

| Stage | Worst relative or absolute gap over all nine |
|---|---|
| Eigengenes against R's irlba (`mes.f64`) | 2.6e-14 |
| Eigengenes against an exact `svd()` (`mes_exact.f64`) | 6.2e-13 |
| kME (R's Harmony eigengenes in, group cells only) | 9.2e-14 |
| Hub genes: same genes, same order within modules; kME | 8.1e-15 |
| `ResetModuleNames` | all nine identical |
| `ReassignModules` | identical in all nine; genes moved: 0 in six, 1 in three |

The two R references differ from each other by the same 1e-13, so the Rust eigengene is as close to
either as they are to each other; the spectral gap of these modules is large, and a module with a
near-degenerate leading pair would separate irlba from the exact vector. Real data exercises
reassignment only weakly (at most one gene); the toy forces it.

Cost on the medium subset (5006 cells, 1000 network genes, 8 programmes): eigengenes 0.52 s, kME 13 ms,
peak resident set 0.63 GiB for the whole process, which includes the loaded count table.

## Not done or not checked

- Full-size data (the 5006-cell subset is the largest run); no scaling measurement beyond it.
- Harmony is out of scope, so kME is validated with R's Harmony eigengenes as input.
- Near-degenerate leading singular values, and dendrograms with tied distances, have no fixture.
- Workspace-wide clippy and the CI test sets are run separately (see the hand-back note).
