# hdWGCNA benchmark record

Status: the planned rerun (three runs each on the small and medium subsets) is PENDING. The machine was not quiet on 2026-12-16 (load average about 2.9 on 16 threads, another session running), and AGENTS.md says timings only count on a quiet machine. Nothing below is a baseline.

## Measured earlier (single runs, release, different load, not repeated)

| What | Small (2,052 cells, 500 genes) | Medium (5,006 cells, 1,000 genes) | Source |
|---|---|---|---|
| 2A prep plus `construct_network` | about 1.0 s, 0.14 GiB | about 1.9 s, 0.32 GiB | `hdwgcna_zhou_prep` example, handoff of 2026-12-15 |
| 2B eigengenes | 84 ms | 524 ms | `hdwgcna_zhou_modules` example |
| 2B kME (over the INH cells) | 4.2 ms | 13 ms | same |
| 2B peak RSS including loading | 0.20 GiB | 0.63 GiB | same |
| R pipeline, for scale only | 41 s, 1.65 GiB | 58 s, 2.37 GiB | not like for like (R includes Seurat object handling) and not retimed |

## Historical micro-benchmark

`cargo run --release -p bixverse-methods --example hdwgcna_bench`: 128 samples x 64 genes, power 6, `min_module_size` 2, 5 warm-ups and 10 runs, `construct_network` only. Median 8.668 ms, minimum 4.369 ms, maximum 16.116 ms (AMD Ryzen AI 7 450, 8 cores and 16 threads, rustc 1.100.1). It measures the single-block engine on a tiny matrix; do not extrapolate.

## To do when the machine is quiet

Announce the run, record `uptime`, run `hdwgcna_bench`, `hdwgcna_zhou_prep` and `hdwgcna_zhou_modules` three times each on both subsets (`regen_real_subsets.sh` builds the small subset inputs), and tabulate median, spread, VmHWM, rustc and CPU. Scalability beyond 1,000 genes (dense genes x genes TOM, per-thread Gram memory for large modules) is the next phase's subject.
