# Independent review of the hdWGCNA port

Internal validation by fresh-context agents (2026-12-16). It is not a substitute for maintainer review. Reviewers received the code, the fixture generators and the installed R packages, not my conclusions; they did not edit the repository.

## 1. Correctness review

Scope: `hdwgcna.rs`, `dynamic_tree_cut.rs`, `module_programmes.rs`, `hdwgcna_prep.rs`, `hdwgcna_modules.rs`, tests and generators. Each finding was reproduced by the reviewer through a throwaway crate calling the public API.

| # | Finding | Disposition |
|---|---|---|
| 1 | `hub_genes` returned `Ok([])` for a module when a kME was NaN (`total_cmp` sorts NaN first) | fixed: NaN kME is an error (`check_labels_and_kme`); test `test_invalid_inputs_are_errors_not_panics_or_silent_results` |
| 2 | `reassign_modules` treated a NaN own kME as negative and moved the gene | fixed, same check and test |
| 3 | `order_eigengenes` silently turned a non-finite correlation into distance 1 (R errors) | fixed: non-finite eigengenes are an error; a constant column stays the documented uncorrelated case (`test_constant_eigengene_is_still_ordered`) |
| 4 | `kme_matrix` panicked on a sample-count mismatch | fixed: returns `Result` (signature change, branch unreleased), also refuses non-finite input |
| 5 | `module_gene_sets` panicked on a label beyond `n_programmes` | fixed: returns `Result` |
| 6 | `kme_from_store` accepted duplicate cells although documented as distinct | fixed, `test_kme_rejects_duplicate_cells` |
| 7 | Eigengenes are not bit-identical across thread counts (first value 0.13983733989642055 at 1 thread, 0.1398373398964049 at 8, relative about 1e-14) | documented in the function doc; tests use tolerances |
| 8 | An all-constant module has an eigengene of rounding noise (6.2e-15 at 1 thread, -8.9e-16 at 8) | documented; not changed |
| 9 | `merge_cut_height` accepted up to 2.0; R rejects above 1 (`mergeCloseModules`) and `blockwiseConsensusModules` warns and returns unmerged modules. Rust side at 1.5 not run to completion by the reviewer | open, decided with the owner: kept as a documented divergence, a question for the maintainer |
| 10 | The agreed memory budget was not in the code | done: `max_memory_bytes: Option<usize>` on `single_cell_module_eigengenes` (error before any cell is read; estimate `8 * sum(m^2)` per rayon thread), `test_memory_budget_refuses_oversized_modules` |

Also fixed before the review, from the known defect: a NaN or infinite eigengene or a non-positive `target_size` or `scale_max` returned NaN output silently (`test_kme_rejects_non_finite_eigengenes`, `test_non_positive_or_non_finite_scales_are_rejected`); `scale_max = +inf` stays valid (it disables clipping). Mutations of the new guards (eigengene finiteness in `kme_from_store`, `target_size`, budget, duplicate cells, kME finiteness) each make a test fail.

Checked by the reviewer and clean: out-of-range or duplicate genes and cells, one cell, all-zero cells, empty gene sets, `u32::MAX` counts, a constant eigengene giving kME 0, a 1e9 offset giving r = 1, empty labels, Spearman ties against R `cor` to 12 digits.

Not reviewed (no claim either way): `dynamic_tree_cut.rs`, `hdwgcna_prep.rs`, the metacell code, bicor against `WGCNA::bicor`, `construct_network` on tied singular values and at extreme scales, automatic power selection against `pickSoftThreshold` on the reviewer's synthetic data (Rust returned "no power meets the cut"; R was not run on it). Parity tests cover these paths on the fixtures, which is a weaker statement.

## 2. WGCNA_rs similarity review

Question: do the token matches of `similarity_audit.py` indicate copied structure? Reviewer read both Rust files, `treeCut.R` `cutreeHybrid` and the head of the WGCNA_rs file. It did not run the tool; token positions were taken from the tsv. It did not read the full bodies of `cutree_hybrid` (about lines 251 to 720) or the structure of `treeCut.R`'s main loop beyond grep hits.

| Pair | Where | Classification | Residual doubt |
|---|---|---|---|
| `dynamic_tree_cut.rs` vs WGCNA_rs `dynamic_tree_cut.rs` (raw 58, abstract 83) | the `TreeCutParams` declaration, derive and `Default` impl | public parameter names and defaults of `cutreeHybrid` (API convention), derive and impl boilerplate | the fields differ in order, types (`u8` vs `u32`), PAM fields are absent here, doc comments are independently worded, and the algorithm bodies are structured differently (WGCNA_rs mirrors R's `Branch` records and `Hclust` merge conventions; this code uses `Branch::{Basic, Composite}` with `absorb` and `finish`, a `classify` closure and `resolve_criteria`). One thing a token tool cannot settle: the core-size rule (`base = n/2 (+1)`, `core = int(base + sqrt(size - base))`) is arithmetically identical to `treeCut.R`, including the `+1` offset and the `<` boundary. Probes `dev/probes/dtc_exp11_core_size.R` and `dtc_exp3_coresize.R` exist and the rule is observable from them, but they were first committed in the same commit as the first implementation (`fbd7c56f`, 2026-12-14), so history cannot show which came first. |
| `dynamic_tree_cut.rs` vs WGCNA_rs `permutation.rs` (abstract 51, raw shorter) | derive plus a `pub name: Type,` field list | syntax-dominated match once identifiers are collapsed; no shared logic, constants, comments or step order | negligible |
| `hdwgcna.rs` vs WGCNA_rs `consensus_modules.rs` (abstract 64) | `HdWgcnaParams` against a 20-field parameter struct | API convention (`deepSplit`, `minModuleSize`, `mergeCutHeight`) and syntax | field sets and defaults not diffed |
| `hdwgcna_prep.rs` vs WGCNA_rs `consensus_modules.rs`, `consensus_tom.rs` (abstract 47) | near the top of the file | not read by the reviewer; likely a struct and derive pattern | unchecked |
| `hdwgcna.rs` vs WGCNA_rs `dynamic_tree_cut.rs` (abstract 50, token 2997) | deep in `hdwgcna.rs` | not read | unchecked |

Evidence supports: the flagged overlaps are in declarations (parameter structs, derives) that follow the R interface and in syntax patterns, and no copied algorithm structure was found in the parts read. It does not show: that the exact core-size and tie rules came from the probes rather than from the R source (a self-attestation in the module header; the spec of published prose is now in `dynamictreecut-spec.md`); nor does it cover the unread bodies. Not a licensing determination, which remains with the maintainer.

The module header of `dynamic_tree_cut.rs` pointed at `docs/provenance/...`, which was never in the repository. It now points at `dev/hdwgcna/`.
