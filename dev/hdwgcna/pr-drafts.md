# Pull request drafts for the hdWGCNA port

Drafts only; nothing here has been published. Three stacked branches, each based on the one before:

1. `feat/hdwgcna-1-engine` on `origin/dev`
2. `feat/hdwgcna-2-network` on 1
3. `feat/hdwgcna-3-single-cell` on 2

The third branch has the same tree as `feat/hdwgcna`, which keeps the full commit history. `provenance.md` is the provenance, licensing and reference-access record for the whole port; it is in branch 1 and linked from each description. Each branch has its docs and generator scripts: the engine branch has the tree-cut spec, probes, the audits and `r-env`; the network branch the fixture generators for its layer; the last branch `validation.md`, `coverage.md`, `benchmarks.md`, `handoff.md` and the Harmony design.

Open for the maintainer before any of this is merged: the licence posture of the tree cut and the WGCNA_rs-derived spans (`review.md` section 3, `provenance.md`). No conclusion is drawn in the record.

## Draft 1: engine (`feat/hdwgcna-1-engine`)

**Title:** feat: dynamic tree cut and soft-power table for hdWGCNA (engine)

**What it adds**
- `methods::dynamic_tree_cut`: dynamicTreeCut's hybrid cut, stage 1 (no PAM), average linkage. `TreeCutParams { min_cluster_size, deep_split, cut_height }`; the other thresholds follow from `deep_split` as in R.
- `methods::hdwgcna`, the power part only: `NetworkType`, `CorrelationMethod` (Pearson, bicor), `PowerFit`, `test_soft_powers` (WGCNA's `pickSoftThreshold` table) and `select_power`. When no power reaches the cut, `select_power` errors and names the best fit reached and its power; R continues with `Inf` and stops later in WGCNA with "power must be between 1 and 50".
- Fixtures and generators (`dev/gen_*`), the tree-cut probes, `r-env` (pinned oracle packages: `versions.tsv`, `install.R`, `check.R`, library path from `HDWGCNA_R_LIB`).

**Validation** (R 4.6.2, WGCNA 1.74, dynamicTreeCut 1.63-1, fastcluster 1.3.0)
- Power diagnostics against `pickSoftThreshold`: about 1e-14 (tolerance 1e-9).
- Tree cut: 90 fixture partitions equal up to label numbering, plus the early-exit regression fixture.
- 600 seeded random trees against `cutreeHybrid`: 474 identical, 126 equal up to label numbering, 0 real mismatches, 0 Rust errors (`dtc_random_parity`, ignored by default, needs R output).
- Real dendrograms: 8 reference runs, 7 identical, 1 renumbering only, 0 mismatches (`dtc_real_tree_parity.R`; the ninth directory lost its `wgcna_params.R`).
- `cargo test -p bixverse-methods --features dge`: 356 passed, 1 ignored. `cargo fmt --all --check` clean. Clippy: only the existing `simd.rs` warnings.

**TODO**: PAM stage; linkages other than average; `TestSoftPowersConsensus`.

**Provenance:** `dev/hdwgcna/provenance.md` (dynamicTreeCut was reimplemented from published prose and black-box runs, and later changes were made with knowledge of `treeCut.R`; the record says exactly which commits).

## Draft 2: network layer (`feat/hdwgcna-2-network`)

**Title:** feat: hdWGCNA network layer (soft power, TOM, tree cut, merge, eigengenes, kME)

**What it adds**
- `construct_network(expression, &HdWgcnaParams) -> HdWgcnaResult`: a single-block hdWGCNA network as `ConstructNetwork` calls WGCNA: eligible genes, correlation (Pearson or bicor), signed or unsigned adjacency, TOM, average linkage, dynamic tree cut, trimming, iterative merge by eigengene distance, eigengenes and kME.
- `HdWgcnaParams::soft_power: SoftPower`: `Auto { scale_free_fit_cut }` (default 0.8) or `Fixed(1..=50)`. Auto selection is always bicor, with R's candidate powers and "power above 3", so it picks R's power on all five Zhou references (8, 12, 12, 8, 8); selecting with Pearson would give 7 on one of them.
- `methods::module_programmes`: eigengene ordering, kME matrix, reassignment, hubs, module naming; nothing in it names hdWGCNA.

**Validation**
- `construct_network` partition against WGCNA's `blockwiseConsensusModules`: identical on the fixtures, including trimming and merging; eigengenes and kME to 1e-10, adjacency, TOM and heights to 1e-12.
- `module_programmes` fixtures from R (9 tests).
- `cargo test -p bixverse-methods --features dge`: 386 passed, 1 ignored. Clippy and fmt as in branch 1.

**Deliberate divergences from R:** ties in reassignment go to the lowest module (R errors); a constant eigengene counts as uncorrelated (R's `orderMEs` errors); a fixed power above 50 or below 1 is rejected as in WGCNA; the soft-power failure is an error that names the best fit.

**TODO**: consensus networks, WGCNA's `reassignThresholdPS` kME reassignment inside `blockwiseConsensusModules`, PAM stage, other linkages.

**Provenance:** `dev/hdwgcna/provenance.md`.

## Draft 3: single cell (`feat/hdwgcna-3-single-cell`)

**Title:** feat: hdWGCNA single-cell eigengenes with optional Harmony correction, kME and metacell preparation

**What it adds**
- `mc_generation::hdwgcna_prep`: gene selection, metacell construction and the normalised metacell expression matrix (`datExpr`). Metacell centres are drawn at random, so they match R in distribution, not draw by draw; the validation feeds R's windows in.
- `mc_generation::hdwgcna_modules`:
  - `single_cell_module_eigengenes(reader, gene_sets, target_size, scale_max, max_memory_bytes, batch: Option<&BatchCorrection>) -> Result<ModuleEigengenes, ScErrors>`, exact per-module SVD over streamed cells.
  - `BatchCorrection { labels, params: Option<HarmonyParamsV2>, seed }`: hdWGCNA's `group.by.vars`. Per module, up to 50 PCs go through `harmony_v2`, and corrected PC1 is signed to the uncorrected eigengene as R does. `params: None` takes the defaults with `k = min(round(N/30), 100)`. Modules under 3 genes and constant eigengenes are listed in `not_corrected`.
  - `ModuleEigengenes { uncorrected, corrected, not_corrected }` and `for_kme()`, which picks the corrected columns as `ModuleConnectivity(harmonized = TRUE)` does. `kme_from_store` and `module_gene_sets`.
- Examples `hdwgcna_zhou_prep`, `hdwgcna_zhou_modules` (the Zhou subsets against R) and `hdwgcna_scale` (100k cells); R reference scripts in `dev/`, including per-module PCA, Harmony and replicate dumps.

**Validation** (hdWGCNA 0.4.13, harmony 2.0.5, Seurat 6.0.1; Zhou small = 4 modules, medium = 8)
- Without `batch` the 17 `hdwgcna_modules` parity tests pass unchanged.
- Harmony eigengenes against R: r(Rust, R) per module 0.976 to 0.994 (small) and 0.991 to 0.998 (medium), within 0.02 of R's own seed-to-seed r (0.977 to 0.994).
- Batch share after correction within 0.02 of R's in every module (largest gap 0.0031 small, 0.0102 medium); median 0.289 to 0.184 (R 0.186) and 0.272 to 0.149 (R 0.143). R does not halve the batch share on these data either, so that was dropped as a gate (`harmony-design.md` section 7, item 9).
- Cell-type share kept at 0.9 of raw in every module; negative control (batch permuted within cell type) keeps worst r 0.986 and 0.993.
- Downstream, INH group: kME from R's own Harmony eigengenes matches R to 1e-13; from the Rust eigengenes the kME gap is 2.9e-2 and 2.4e-2, against 2.6e-2 and 1.6e-2 between two R runs of the same correction; shared hubs 29 of 30 and 69 of 70 (R replicate against replicate: 29 of 30 and 70 of 70); 0 and 1 genes reassigned, none differing from R.
- Scale (provisional, shared machine): 100k cells, 50 modules, 9 to 10 s plain and 21 s with Harmony, peak 2.4 to 3.7 GiB; smallest `max_memory_bytes` 138,240,000 (plain, 16 threads) and 1,600,000,000 (Harmony); a smaller budget returns an error naming it (`benchmarks.md`).
- `cargo test -p bixverse-sc --features multi-modal,cnv`: 822 passed, 1 ignored (the auto-power test that needs the R reference directories).

**Review fixes in this branch:** batch labels must be level indices below the cell count (a hash used as a label used to abort in the allocator), the seed must fit in 32 bits, and a Harmony `k` of 0 is an error.

**TODO** (`handoff.md`): PAM and other linkages; `vars.to.regress`; Gaussian kernel; grouping modules with extra passes when their PCs exceed `max_memory_bytes`. `max_memory_bytes` bounds the cross-products and the PC embedding, not the process peak. The Python and R bindings are not in this change. Not verified: stores on disk at scale, `d = 1` with `k` above the cell count, the GPU and MLX twins, other platforms than Linux x86_64.

**Provenance:** `dev/hdwgcna/provenance.md`.
