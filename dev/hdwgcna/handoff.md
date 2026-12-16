# hdWGCNA handoff (2026-12-16, after the consolidation phase)

Worktree `worktrees/bixverse-hdwgcna`, branch `feat/hdwgcna`, 44 commits ahead of `origin/dev` `75c446c2` (fetched 2026-12-16: `main` and `origin/dev` had not moved). Everything is local: nothing pushed, no PR, scbix untouched. Companion branch `feat/hdwgcna-on-0.15` (worktree `worktrees/bixverse-hdwgcna-on-0.15`) is `feat/hdwgcna` merged with `origin/review-0.15.0` plus the AUCell/UCell interop test.

## Where things are

Index in `README.md`. Code: `crates/bixverse-methods/src/methods/{hdwgcna,dynamic_tree_cut,module_programmes}.rs`, `crates/bixverse-sc/src/mc_generation/{hdwgcna_prep,hdwgcna_modules}.rs`. Tests: `crates/*/tests/{hdwgcna_*,module_programmes}*.rs` and fixture modules.

## Gate at `0103efa0` (2026-12-16, Linux x86_64)

| Check | Result |
|---|---|
| `cargo test -p bixverse-methods --features dge` | 381 passed, 0 failed |
| `cargo test -p bixverse-sc --features multi-modal,cnv` | 813 passed, 0 failed |
| `cargo check -p bixverse-methods`, `-p bixverse-sc` with `--no-default-features --all-targets` | exit 0 |
| `cargo fmt --all --check` | clean |
| workspace clippy (AGENTS.md line, without `bixverse-rs/mlx`, which does not compile on Linux) | exit 0; no diagnostic in an hdWGCNA file (warnings elsewhere: `accelerate_gemm_bench.rs`, `milo/de.rs`, `tests/sctransform.rs`, `tests/gene_trends.rs`) |
| `dev/hdwgcna/regen_fixtures.sh` | 8 of 8 byte-identical |
| 0.15.0 merge (`compat-0.15.md`) | 381 and 792 passed, no conflicts |

Not run: `bixverse-r` (needs R), facade, GPU, atac, large-test suites, clippy with `mlx`, Windows and macOS CI.

## Consolidation results

Pinned R environment and scripted regeneration (`r-env/`, `regen_*.sh`); provenance disclosure and token-similarity audit (`provenance.md`, `similarity-audit.md`); independent review with fixes (`review.md`); 0.15.0 compatibility (`compat-0.15.md`); reuse audit with classification and a programme contract (`reuse-audit.md`); coverage of all 144 exports, validation and benchmark records.

## Open items

Blockers before an upstream PR:
1. Maintainer decision on the licence posture (provenance rows marked `read`) and on the `WGCNA_rs` spans in `review.md`.
2. Wait for #168 and repeat `compat-0.15.md` immediately before submitting.
3. Real-data validation pending: medium seed-1 reference, reseeded `rs_*` references, Harmony-corrected eigengenes (see `validation.md`).
4. PR split: three stacked PRs (Phase 1, 2A, 2B) preferred, subject to the maintainer; squash policy unasked.
5. `merge_cut_height` range question (`review.md` finding 9).

Optional: `cor_two_matrices` for `kme_matrix` (only with a parity test and a benchmark); benchmark rerun on a quiet machine; clippy on a Mac with `mlx`; whether the `mlx` bench failure also occurs on `origin/dev`.

Later phases (not started): scalability (dense genes x genes TOM, per-thread cross-product memory, budget now exposed), upstream submission, scbix integration (`worktrees/scbix-hdwgcna` draft untouched and stale), further functionality.

## Rules learned

Seurat's `[` resets the RNG, so `ref_*/seed2-4` are copies of seed 1. Run one R job at a time. Generators overwrite fixture modules: run `regen_fixtures.sh`, which restores them. A worktree must sit under `worktrees/` or it builds into its own `target/`.
