"""One-call steps for the usual analysis, also reachable as `bv.st`.

Thin verbs over the explicit functions: they check the request, call the `bv`
function underneath and store its result, so both can be mixed on the same
experiment.

```python
import bixverse as bv
import polars as pl

sc = bv.st.load("experiments/pbmc", "filtered_feature_bc_matrix.h5")
bv.st.qc(sc)
bv.st.scrublet(sc)
bv.st.filter_cells(sc, ~pl.col("qc_outlier") & ~pl.col("predicted_doublet"))
bv.st.hvg(sc)
bv.st.pca(sc)
bv.st.neighbours(sc)
bv.st.cluster(sc)
bv.st.umap(sc)
res = bv.st.markers(sc, "leiden")
```

With several samples, pass `batch_key`: the capture (lane) to `scrublet`, the
sample to `qc` and `hvg`. Then run `bv.integrate.harmony(sc, "donor")` after the PCA
and `bv.st.neighbours(sc, use_rep="harmony")`.

**What lands where.** `qc`, `scrublet` and `cluster` write obs columns, `hvg`
writes `sc.map.hvg`, `pca`, `neighbours` and `umap` write `sc.cache`; all return
nothing. `markers` returns a polars frame and writes nothing. Two steps remove
cells: `load` leaves out the cells and genes below its `qc_params`, and
`filter_cells` narrows the selection.

**Gotchas.** `load`, `qc` and `scrublet` refuse to replace what is there unless
`overwrite=True`. `filter_cells` clears the HVG selection, so run `hvg` after it.
`umap` needs `pip install bixverse[embed]`.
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
    scrublet,
    umap,
)

__all__ = [
    "cluster",
    "filter_cells",
    "hvg",
    "load",
    "markers",
    "neighbours",
    "pca",
    "qc",
    "scrublet",
    "umap",
]
