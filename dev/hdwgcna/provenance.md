# hdWGCNA provenance and licensing

Bixverse is MIT. WGCNA, dynamicTreeCut, hdWGCNA, py-hdWGCNA and WGCNA_rs are GPL. This is a disclosure of what the Rust code was derived from and what its authors read. It does not claim a clean-room process. Licence approval is the maintainer's decision. Companion documents: `similarity-audit.md`, `r-env/versions.tsv`.

## References (read-only checkouts under `references/hdwgcna/`, outside any repository)

| Reference | Revision | Licence | Used as |
|---|---|---|---|
| hdWGCNA | `099a331`, DESCRIPTION 0.4.13 | GPL-3.0 | black-box oracle (installed from this checkout) and read for call arguments |
| WGCNA (CRAN mirror) | `61a2a7d`, 1.74 | GPL-2.0+ | black-box oracle; installed source of some functions read (below) |
| dynamicTreeCut (CRAN mirror) | `de1f3f3`, 1.63-1 | GPL-2.0+ | black-box oracle only |
| fastcluster | 1.3.0 (CRAN) | `FreeBSD \| GPL-2 \| file LICENSE` (DESCRIPTION; permissive terms in the installed `LICENSE`, copyright Daniel Muellner and Google Inc.) | black-box oracle for `hclust`; no code ported (the linkage is Bixverse core `linkage`) |
| py-hdWGCNA (omicverse) | `c7abb62` | GPL-3.0 | similarity audit only |
| WGCNA_rs | `3cfc2ca`, v1.74.3 | GPL-2.0-or-later | similarity audit only |

## Exposure by component

Levels: `black box` (outputs only), `consulted` (parameter names, defaults, call arguments or symbol locations), `read` (function body read by the implementer). Dated 2026-12-16; derived from the session record, not from a log of every file opened.

| Rust | Reference function | Exposure | Pinned by |
|---|---|---|---|
| `hdwgcna.rs`: soft power table, scale-free fit | `pickSoftThreshold`, `scaleFreeFitIndex` | black box, documented definition | `hdwgcna_softpower_fixtures`, `hdwgcna_fixtures` |
| `hdwgcna.rs`: bicor, zero-MAD fallback | `bicor` | black box experiments | `hdwgcna_fixtures` |
| `hdwgcna.rs`: network construction | hdWGCNA `ConstructNetwork.R`, `SoftPowers.R` | consulted (parameter defaults, call arguments) | `hdwgcna_chain_fixtures` |
| `hdwgcna.rs`: module merge and trimming | `mergeCloseModules`, `moduleMergeUsingKME` | black box | `hdwgcna_trimming_fixtures` |
| `dynamic_tree_cut.rs` | `cutreeHybrid` | published prose (Langfelder 2008) plus experiments `dev/probes/dtc_*`; implementer not isolated from earlier WGCNA symbol searches | `dynamictreecut_fixtures`, 90 stage-1 partitions |
| `hdwgcna_prep.rs` | hdWGCNA gene selection, metacells, `SetDatExpr` | black box against the installed package; call arguments consulted | `hdwgcna_prep_fixtures` |
| `module_programmes.rs`: `order_eigengenes` | `orderMEs`, `.clustOrder` | read (installed source) | `module_programmes_fixtures` |
| `module_programmes.rs`: `reassign_modules`, `hub_genes`, `reset_module_names` | `ReassignModules`, `GetHubGenes`, `ResetModuleNames` | read (installed source) | `module_programmes_fixtures` |
| `module_programmes.rs`: `kme_matrix` | `ModuleConnectivity` | read (installed source) | `module_programmes_fixtures`, `hdwgcna_modules_fixtures` |
| `hdwgcna_modules.rs` | `ModuleEigengenes`, `ComputeModuleEigengene`, Seurat `ScaleData` | read (installed source of the first two); the streaming sparse kernel is original | `hdwgcna_modules_fixtures`, real subsets |
| `hdwgcna_meta_cells.rs` | pre-existing upstream code | not ours | n/a |

Phase 2B reading was not recorded in the earlier provenance document; this table is its correction.

## Independence and similarity

Reading a GPL function body before writing a numerically identical function is the exposure that matters. For the rows marked `read`, the implementations are one-line-per-rule label operations whose behaviour is fixed by the fixtures; the streaming eigengene and kME kernels have no counterpart in the references (the references densify). `similarity-audit.md` reports no raw run above 18 tokens against any R, C or Python source, and a 58-token raw run against `WGCNA_rs` that is a parameter declaration.

Not done: a strict clean-room re-implementation. Open for the maintainer: whether the `read` rows are acceptable under MIT, or should be re-derived by an implementer who has not seen the source.

## Datasets and oracles

R 4.6.2 with the pinned set in `r-env/versions.tsv` (`check.R` verifies it, `install.R` builds it). Zhou 2020 control dataset: `~/.cache/bixverse-data/hdwgcna/Zhou_2020_control.rds`, 568,407,993 bytes, sha256 `b270f152b0b7c8a3d0c1788643318c4a5a1233599a70d87e19d9b190edaa6627`. The original download URL was not recorded.

## Published references

Langfelder, Zhang, Horvath 2008, Bioinformatics 24(5):719-720. Langfelder and Horvath 2008, BMC Bioinformatics 9:559. Hao et al. 2021 (Seurat) for the scaling definition; Morabito et al. 2023 (hdWGCNA), Cell Reports Methods.

## Tree-cut sources read after the original implementation

Added 2026-12-16. The review recorded in `review.md` section 3 (commit `5434e3f9`) read `references/hdwgcna/dynamicTreeCut/R/treeCut.R` (and, in part, `cutreeDynamic.R`, `cutreeWrapper.R` and the `.Rd` files) and the whole of WGCNA_rs `crates/wgcna-stats/src/dynamic_tree_cut.rs` (`3cfc2ca`), side by side with `dynamic_tree_cut.rs`. The early-exit fix to `dynamic_tree_cut.rs` and the random-tree parity test that followed were therefore written with knowledge of R's source: the early exit is `treeCut.R` lines 270-276 (`nMergeBelowCut`), which the review found missing. The `dynamic_tree_cut.rs` row of the exposure table above describes the original implementation only.

What this file recorded before that review, quoted unchanged:

- Reference table, dynamicTreeCut row: "black-box oracle only".
- Exposure table, `dynamic_tree_cut.rs` row: "published prose (Langfelder 2008) plus experiments `dev/probes/dtc_*`; implementer not isolated from earlier WGCNA symbol searches".
- Preamble to the exposure table: "Dated 2026-12-16; derived from the session record, not from a log of every file opened."
- After the table: "Phase 2B reading was not recorded in the earlier provenance document; this table is its correction." (The Phase 2B rows are `module_programmes.rs` and `hdwgcna_modules.rs`; the tree-cut row is not among them and this sentence says nothing about `treeCut.R`.)
- Module header of `dynamic_tree_cut.rs`: "This is not a strict clean-room: the implementer was not context-isolated from the repository. No dynamicTreeCut source was read".
- WGCNA_rs row: "similarity audit only".
