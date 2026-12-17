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

## Index exposure: gitnexus and codegraph (2026-12-17)

Facts only, from file times, `git log` author dates and the Claude Code session logs in `~/.claude/projects/` for this workspace. No conclusion is drawn here. Times are Europe/Brussels (UTC+1); the logs store UTC and are converted.

### Repositories indexed

| Repository | Commit | gitnexus index (`.gitnexus`, last modified) | codegraph (`.codegraph` created, last modified) |
|---|---|---|---|
| hdWGCNA | `099a331` | 2026-12-15 15:27:12 | 2026-12-14 14:52:53, 2026-12-15 15:27:02 |
| py-hdWGCNA | `c7abb62` | 2026-12-15 15:27:24 | 2026-12-14 14:53:17, 2026-12-15 15:27:13 |
| WGCNA_rs | `3cfc2ca` | 2026-12-15 15:27:33 | 2026-12-14 14:54:15, 2026-12-15 15:27:24 |
| dynamicTreeCut | `de1f3f3` | 2026-12-15 15:27:38 | 2026-12-14 14:54:15, 2026-12-15 15:27:33 |

- R WGCNA (`61a2a7d`, 1.74) is on disk at `references/hdwgcna/WGCNA` and is not in `gitnexus list`. It has a codegraph index (created 2026-12-14 14:54:15, last modified 14:54:41; 76 files, 786 nodes when queried on 2026-12-14).
- The codegraph indexes of all five checkouts were created on 2026-12-14 between 14:52 and 14:55, before the first commit on `feat/hdwgcna` that touches the five hdWGCNA source files (`7838b9a6`, 2026-12-14 15:39:11).
- The times above are directory modification times, not logs of when each index run finished.

### Commits touching the hdWGCNA source files

Files: `dynamic_tree_cut.rs`, `hdwgcna.rs`, `module_programmes.rs` (all `crates/bixverse-methods/src/methods/`), `hdwgcna_modules.rs`, `hdwgcna_prep.rs` (`crates/bixverse-sc/src/mc_generation/`). 30 commits on `feat/hdwgcna`, by author date.

Before 2026-12-15 15:27 (12): `7838b9a6` 12-14 15:39, `16c2ec26` 12-14 15:58, `23b3113b` 12-14 16:11, `fafc3fb6` 12-14 17:30, `2148d169` 12-14 17:34, `fbd7c56f` 12-14 17:47, `3ed1229c` 12-15 11:52, `282244e3` 12-15 12:24, `87a42eaf` 12-15 12:32, `8ac47394` 12-15 14:14, `80b73c63` 12-15 14:56, `0ed8bad8` 12-15 14:58.

After 2026-12-15 15:27 (18): `dd7ec9f0` 12-15 16:00, `929e2332` 12-15 16:07, `fb1d8543` 12-15 16:31, `ad6bb9c1` 12-16 12:11, `d4c4b78d` 12-16 12:30, `d027793c` 12-16 12:45, `085b62df` 12-16 12:57, `9d44a0e0` 12-16 12:58, `5d433559` 12-16 13:02, `dfdc4c5a` 12-16 13:10, `b61aa89e` 12-16 15:11, `ad1f1635` 12-16 15:48, `aec4c70f` 12-16 15:49, `a3306d0c` 12-16 17:20, `2af352b8` 12-16 17:23, `e54ed772` 12-17 09:29, `84a0db21` 12-17 09:30, `ed7eb317` 12-17 09:30.

`module_programmes.rs` has 5 commits, all after the index time (`d4c4b78d`, `d027793c`, `9d44a0e0`, `dfdc4c5a`, `ad1f1635`). `5434e3f9` (tree-cut review, 12-16 17:02) touches only documents and is not in the list.

### What the logs show

- No `tool_use` named `mcp__gitnexus*` or `mcp__codegraph*` appears in any session log of this workspace (searched including subagent logs). There is no `.mcp.json` in the workspace or this worktree, and `~/.claude.json` and `~/.claude/settings.json` do not contain `gitnexus` or `codegraph`. The logs do not record which MCP servers were loaded in a session, so whether a gitnexus MCP server was available is not shown.
- gitnexus was used through its command line (Bash). The only `gitnexus` query commands in the logs from 2026-12-14 onward (excluding this session's own searches of the logs) are two runs of `gitnexus impact calc_tom` on 2026-12-14 16:25:56Z (17:25:56), one with `--repo bixverse-rs` (it returned an ambiguity error naming two registered `bixverse-rs` paths) and one with `--repo` set to the path of `core/bixverse-rs`, plus `gitnexus impact --help`. The rest are `list`, `analyze` and `group sync`. No `gitnexus query`, `context` or `cypher` call, and no call against a reference checkout, is in the logs; after the 2026-12-15 15:27 index the only gitnexus calls are `list` and `analyze` runs.
- codegraph was queried through its command line on 2026-12-14 at 16:25:58Z (17:25:58 local): `codegraph query` for `TOMsimilarity`, `moduleEigengenes` and `mergeCloseModules` in `references/hdwgcna/WGCNA`; the results listed `src/networkFunctions.c:408`, `R/blockwiseModulesC.R:115` and `R/Functions.R:31`. That is before `fafc3fb6` (17:30) and after `16c2ec26`.
- The logs also show direct `Read` and shell calls (`cat`, `grep`, `sed`) on paths under `references/hdwgcna/` for `hdWGCNA`, `WGCNA`, `WGCNA_rs`, `dynamicTreeCut` and `py-hdWGCNA` in sessions from 2026-12-14 to 2026-12-17. The logs list the paths, not what was read; the reading that this file records is in the sections above.
- Not checked: gitnexus MCP or CLI use outside `~/.claude/projects/` for this workspace, terminal history outside Claude Code, and any index served to a session by a hook.
