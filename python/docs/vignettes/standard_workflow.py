# %% [markdown]
# # The standard workflow, one call per step
#
# Load, QC, doublets, HVGs, PCA, batch correction, clusters, UMAP, markers,
# conditions. You have typed that sequence a hundred times and so have we.
# `bixverse.standard`, or `bv.st` for short, is that sequence with one call per
# step.
#
# There are no methods of its own in there. Every call checks what you asked for,
# runs the explicit `bv` function and stores the result where the rest of the
# package expects it. That means you can swap any step for the explicit version
# and carry on. The step by step route is in
# [Analysing PBMCs](pbmc_single_cell.ipynb).
#
# You need the `embed` and `plots` extras.

# %%
import tempfile
from pathlib import Path

import matplotlib.pyplot as plt
import polars as pl

import bixverse as bv

_ = pl.Config.set_tbl_rows(20).set_fmt_str_lengths(60)

# %% [markdown]
# ## Load
#
# [Kang, et al.](https://doi.org/10.1038/nbt.4042): PBMCs from eight lupus
# donors, half of each sample stimulated with IFN-β. The two halves were pooled
# across donors and run as one capture each.
#
# `load` looks at the path and picks the reader: `.h5ad`, `.zarr`, 10x `.h5` or a
# Cell Ranger directory. It refuses to write over an experiment that is already
# there unless you pass `overwrite=True`.

# %%
kang_path = bv.io.download_kang_pbmc()

tempdir_kang = tempfile.TemporaryDirectory()
kang_dir = Path(tempdir_kang.name) / "kang"

sc = bv.st.load(kang_dir, kang_path, verbose=False)

sc

# %% [markdown]
# Three obs columns matter here: `ind` is the donor, `stim` the condition (and
# the capture) and `cell` the published cell type.

# %%
sc.obs(cols=["cell_id", "ind", "stim", "cell", "multiplets", "lib_size", "nnz"]).head()

# %% [markdown]
# ## Flag, then filter
#
# `qc` flags cells with a low library size, few genes or a high mitochondrial
# share, by MAD and within each `batch_key`. The mitochondrial genes are found by
# their `MT-` prefix, and `qc` raises when nothing matches. This data set ships
# without them, so we say so with `mito_prefix=None`.

# %%
bv.st.qc(sc, batch_key="ind", mito_prefix=None)

# %% [markdown]
# Doublets form within a capture. The `batch_key` is the lane, not the donor!

# %%
bv.st.scdblfinder(sc, batch_key="stim", verbose=False)

# %% [markdown]
# `bv.st.scrublet` takes the same arguments and writes to the same columns, so
# give it another `key_added` if you want both.

# %%
bv.st.scrublet(sc, batch_key="stim", key_added="scrublet", verbose=False)

# %% [markdown]
# The donors were demultiplexed by genotype, so for once we know most of the
# doublets that mix two donors. How did the two methods do?

# %%
sc.obs().group_by("multiplets").agg(
    pl.len().alias("cells"),
    pl.col("predicted_doublet").mean().alias("scdblfinder"),
    pl.col("scrublet").mean().alias("scrublet"),
).sort("cells", descending=True)

# %% [markdown]
# Some of the flagged singlets will be real doublets: genotypes can't see two
# cells of the same donor in one droplet.
#
# So far nothing has been removed. `filter_cells` takes a polars expression over
# obs and keeps the cells for which it is true. Calls stack,
# `sc.reset_cells_to_keep()` brings everything back.

# %%
bv.st.filter_cells(
    sc,
    ~pl.col("qc_outlier")
    & ~pl.col("predicted_doublet")
    & (pl.col("multiplets") == "singlet")
    & pl.col("cell").is_not_null(),
)

sc

# %% [markdown]
# ## From genes to clusters
#
# HVGs come after the filter, because `filter_cells` clears the selection. With a
# `batch_key` the genes are ranked by their average score over the batches.

# %%
bv.st.hvg(sc, batch_key="ind", verbose=False)
bv.st.pca(sc, verbose=False)

# %% [markdown]
# Monocytes react so strongly to IFN-β that they would split by condition. For
# cell types we want them together, so Harmony goes in between. It has no one-call
# version, the explicit function slots straight in.
#
# Now there are two embeddings, and `neighbours` won't guess which one you meant.
# Leave out `use_rep` here and it raises.

# %%
bv.integrate.harmony(sc, "stim", verbose=False)

bv.st.neighbours(sc, use_rep="harmony", verbose=False)
bv.st.cluster(sc, resolution=0.5)
bv.st.umap(sc)

# %%
fig, axes = plt.subplots(1, 3, figsize=(18, 5))
for ax, column in zip(axes, ("leiden", "cell", "stim"), strict=True):
    bv.pl.embedding_plot(sc, "umap", column, discrete=True, ax=ax)
fig.tight_layout()
plt.show()

# %% [markdown]
# ## Markers
#
# `markers` runs a Wilcoxon test of every group against the rest. It is
# one-sided, for genes that are up. If var has gene symbols, they come along as
# `gene_name`.

# %%
res_markers = bv.st.markers(sc, "leiden", verbose=False)

res_markers.filter(pl.col("fdr") <= 0.05).sort(
    "grp", "lfc", descending=[False, True]
).group_by("grp", maintain_order=True).agg(
    pl.col("gene_name").cast(pl.String).head(5).str.join(", ").alias("top_genes")
)

# %% [markdown]
# Cells are the replicates in this test. Fine for describing clusters, wrong for
# comparing conditions. The
# [differential expression vignette](differential_expression.ipynb) shows how
# wrong.
#
# ## Comparing conditions
#
# `pseudobulk_de` sums the cells per donor and condition and hands them to edgeR,
# one population at a time. `compare` is the column, the level and the reference,
# so a positive `log2_fc` is up under stimulation.

# %%
res_pb = bv.st.pseudobulk_de(
    sc,
    ["ind", "stim"],
    design="~ ind + stim",
    compare=("stim", "stim", "ctrl"),
    groupby="cell",
    subject_key="ind",
    verbose=False,
)

res_pb.group_by("group", maintain_order=True).agg(
    pl.len().alias("tested"),
    (pl.col("fdr") <= 0.05).sum().alias("significant"),
    pl.col("n_subjects_level").first(),
    pl.col("n_subjects_reference").first(),
)

# %% [markdown]
# Don't read the number of significant genes as the size of the response. The rarer
# cell types have fewer counts per pseudobulk, so fewer genes get tested and
# the power drops.
#
# Every donor is in both arms, which makes this a paired design. Forget that and
# leave out `design`: the call raises and tells you what to write, instead of
# quietly dropping the pairing.

# %%
try:
    bv.st.pseudobulk_de(sc, ["ind", "stim"], compare=("stim", "stim", "ctrl"))
except ValueError as e:
    print(e)

# %% [markdown]
# `nebula` keeps the single cells and models the donor as a random effect. It fits
# one model per gene, so we give it the CD14+ monocytes and their 500 most variable
# genes. The `bv.st` calls take a subset from the HVGs onwards.

# %%
mono = bv.SingleCellsSubset(sc, "cell", "CD14+ Monocytes")
bv.st.hvg(mono, n_top_genes=500, verbose=False)

res_nebula = bv.st.nebula(
    mono,
    "ind",
    compare=("stim", "stim", "ctrl"),
    genes_to_use=mono.gene_ids(mono.map.hvg),
    verbose=False,
)

res_nebula.select(
    "gene_name", "log2_fc", "log2_fc_se", "p_value", "fdr", "one_level_only"
).sort("log2_fc", descending=True).head(10)

# %% [markdown]
# Watch `one_level_only`. It marks genes with counts in one condition only, where
# the fold change has no meaning.
#
# Do the two methods agree on the monocytes? By default NEBULA corrects for the
# library size alone, while edgeR adds TMM factors on top.
# `offset="adjusted"` gives NEBULA one factor per donor and condition too, so we
# run both.

# %%
res_adjusted = bv.st.nebula(
    mono,
    "ind",
    compare=("stim", "stim", "ctrl"),
    genes_to_use=mono.gene_ids(mono.map.hvg),
    offset="adjusted",
    verbose=False,
)

mono_pb = res_pb.filter(pl.col("group") == "CD14+ Monocytes")

fig, axes = plt.subplots(1, 2, figsize=(10, 5), sharex=True, sharey=True)
for ax, title, res in zip(
    axes, ("library", "adjusted"), (res_nebula, res_adjusted), strict=True
):
    both = mono_pb.join(
        res.filter(~pl.col("one_level_only")), on="gene_id", suffix="_nebula"
    )
    shift = (both["log2_fc_nebula"] - both["log2_fc"]).median()
    ax.axline((0, 0), slope=1, color="grey", linewidth=1)
    ax.scatter(both["log2_fc"], both["log2_fc_nebula"], s=8)
    ax.set_title(f'offset="{title}", median difference {shift:.2f}')
    ax.set_xlabel("log2 FC, pseudobulk edgeR")
axes[0].set_ylabel("log2 FC, NEBULA")
fig.tight_layout()
plt.show()

# %% [markdown]
# The plain library size shifts everything down. Genes that go up more than 4-fold
# take 3% of the counts of a control monocyte and 28% of a stimulated one, so
# every other gene looks lower than it is. The adjusted offset takes that out. It
# assumes that most genes don't change, so stay with the default if you expect a
# global shift.
#
# ## Save and reopen
#
# obs and var are on disk already. `bv.io.save` adds the cell filter, HVGs, PCA,
# graph and embeddings.

# %%
bv.io.save(sc)

bv.io.load_existing(kang_dir)

# %% [markdown]
# ## When to leave `bv.st`
#
# The argument names follow scanpy where there is an equivalent, so
# `n_top_genes` here is `hvg_no` in `bv.pp.find_hvg`. The
# [reference page](../api/standard.md) has the full translation table.
#
# Go to the explicit functions for interactions, several contrasts or a
# continuous variable of interest (`bv.de.pseudobulk_dge`, `bv.de.nebula`), the
# union of HVGs over batches (`bv.pp.find_hvg_batch_aware`), or the full doublet
# record with its thresholds (`bv.doublets`).

# %%
tempdir_kang.cleanup()
