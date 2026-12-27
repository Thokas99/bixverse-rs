"""The usual single-cell analysis, one call per step. Also reachable as `bv.st`.

Each call checks the request, runs the explicit `bv` function underneath and
stores its result, so you can mix both on the same experiment.

```python
import bixverse as bv
import polars as pl

sc = bv.st.load("experiments/pbmc", "pbmc.h5ad")  # obs names donor and lane
bv.st.qc(sc, batch_key="donor")
bv.st.scdblfinder(sc, batch_key="lane")  # the capture
bv.st.filter_cells(sc, ~pl.col("qc_outlier") & ~pl.col("predicted_doublet"))
bv.st.hvg(sc, batch_key="donor")
bv.st.pca(sc)
bv.integrate.harmony(sc, "donor")  # correct the embedding across donors
bv.st.neighbours(sc, use_rep="harmony")
bv.st.cluster(sc)
bv.st.umap(sc)
res = bv.st.markers(sc, "leiden")
bv.pl.embedding_plot(sc, "umap", "leiden", discrete=True, label_by="leiden")
```

**One sample, one capture.** Leave out every `batch_key`, the `harmony` line and
`use_rep`.

**Reopen.** `bv.io.save(sc)` keeps the cell filter, HVGs, PCA, graph and UMAP, and
`bv.io.load_existing("experiments/pbmc")` brings them back. `load` with
`overwrite=True` starts over, without your obs columns.

**Doublets.** `scdblfinder` trains a classifier on simulated doublets, `scrublet`
scores each cell by its simulated neighbours and is quicker. Both take the same
main arguments:

```python
bv.st.scdblfinder(sc, batch_key="lane", expected_doublet_rate=0.08)
bv.st.scrublet(sc, batch_key="lane", key_added="scrublet")
```

**Compare conditions.** Sum the cells of each donor and condition:

```python
res = bv.st.pseudobulk_de(
    sc,
    ["donor", "stim"],
    design="~ donor + stim",
    compare=("stim", "stim", "ctrl"),
    groupby="cell_type",
    subject_key="donor",
)
```

Or model the single cells, with the donor as a random effect:

```python
res = bv.st.nebula(
    sc, "donor", compare=("stim", "stim", "ctrl"), groupby="cell_type"
)
```

**What lands where.**

| Call | Writes |
|---|---|
| `load` | a new experiment on disk; cells and genes below `qc_params` are left out |
| `qc` | obs `qc_outlier`, `qc_outlier_mito` |
| `scdblfinder`, `scrublet` | obs `predicted_doublet`, `predicted_doublet_score` |
| `filter_cells` | the cell selection |
| `hvg` | `sc.map.hvg` |
| `pca`, `neighbours`, `umap` | `sc.cache` |
| `cluster` | obs `leiden` |
| `markers`, `pseudobulk_de`, `nebula` | nothing, returns a polars frame |

**Same thing, other names.** The explicit calls underneath, and their errors, spell
some arguments differently:

| Here | Explicit `bv` call |
|---|---|
| `n_top_genes` | `hvg_no` |
| `batch_key` | `batch_column` for HVGs, `group_by` in `bv.doublets` |
| `subject_key` | `subject_col` |
| `n_comps` | `no_pcs` |
| `use_rep` | `embd_to_use` |
| `n_neighbors`, `knn_method` | `k`, `knn_method` of `NeighboursParams` |
| `resolution` | `res` |
| `key_added` | `name`, or `slot_name` for the UMAP |
| `groupby` in `markers` | `column_of_interest` |

**Gotchas.** `load`, `qc` and the doublet steps refuse to replace what is there
unless `overwrite=True` (the `bv.io` loaders replace by default). Plots take
`gene_id`, not `gene_name`. `filter_cells` clears the HVG selection, so run `hvg`
after it. `umap` needs `pip install bixverse[embed]`. For interactions, several
contrasts or a continuous variable of interest, build the design yourself and use
`bv.de.pseudobulk_dge` or `bv.de.nebula`.
"""

from bixverse._core.standard import (
    cluster,
    filter_cells,
    hvg,
    load,
    markers,
    neighbours,
    pca,
    qc,
    scdblfinder,
    scrublet,
    umap,
)
from bixverse._core.standard_de import nebula, pseudobulk_de

__all__ = [
    "cluster",
    "filter_cells",
    "hvg",
    "load",
    "markers",
    "nebula",
    "neighbours",
    "pca",
    "pseudobulk_de",
    "qc",
    "scdblfinder",
    "scrublet",
    "umap",
]
