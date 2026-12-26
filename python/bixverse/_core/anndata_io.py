"""Experiments as `anndata.AnnData` objects, in memory or from a saved directory.

`to_anndata` builds the object from an opened experiment or subset,
`add_to_anndata` puts its results on an object you already have, `convert`
writes a saved experiment directory to h5ad or Zarr without keeping it open.
pandas, anndata and dask are only imported inside these functions, so
`import bixverse` needs none of them (the `anndata` extra installs them).
"""

from __future__ import annotations

import warnings
from collections.abc import Mapping
from pathlib import Path
from typing import TYPE_CHECKING, Literal, no_type_check

import numpy as np
from beartype import beartype

from bixverse import _bixverse
from bixverse._core.io import load_existing
from bixverse._core.single_cells import Selection, SingleCells, get_counts
from bixverse._core.subset import SingleCellsSubset
from bixverse._core.writers import (
    H5adColumn,
    _encode,
    _ids,
    _prepare_export,
    _resolve_layers,
    save_h5ad,
    save_zarr,
)
from bixverse._validate import Verbose

if TYPE_CHECKING:  # pragma: no cover - typing only
    import dask.array as da
    import pandas as pd
    from anndata import AnnData

# cells per block of a lazy matrix
_LAZY_CHUNK = 1_000

###########
# Helpers #
###########


@no_type_check  # beartype cannot resolve the typing-only pandas import
def _table(ids: list[str], columns: list[H5adColumn]) -> pd.DataFrame:
    """An obs / var table from the columns the writers encode.

    Categoricals come out as pandas categoricals, as when the file is read.
    """
    import pandas as pd

    index = pd.Index(ids)
    data = {}
    for name, kind, payload in columns:
        match kind:
            case "categorical":
                codes, levels = payload
                data[name] = pd.Series(
                    pd.Categorical.from_codes(codes, levels), index=index
                )
            case "string":
                # object, as anndata reads it back (pandas 3 would infer `str`)
                data[name] = pd.Series(payload, index=index, dtype=object)
            case "int" | "float" | "bool":
                data[name] = pd.Series(payload, index=index)
            case _:
                raise ValueError(f"Unknown column kind {kind!r}.")
    return pd.DataFrame(data, index=index)


@no_type_check  # beartype cannot resolve the typing-only dask import
def _lazy_counts(
    sc: SingleCells | SingleCellsSubset,
    cells: np.ndarray,
    genes: np.ndarray | None,
    layer: Literal["raw", "norm"],
) -> da.Array:
    """`get_counts` as a dask array of CSR blocks, read when computed."""
    import dask.array as da
    from scipy.sparse import csr_matrix

    n_genes = sc.n_genes if genes is None else len(genes)

    def read(block_info=None):
        lo, hi = block_info[None]["array-location"][0]
        # the cells are settled: a filter changed later must not move the rows
        return get_counts(
            sc,
            cells=cells[lo:hi],
            genes=genes,
            layer=layer,
            use_cells_to_keep=False,
        ).scipy_csr()

    shape = (len(cells), n_genes)
    return da.map_blocks(
        read,
        chunks=da.core.normalize_chunks((_LAZY_CHUNK, n_genes), shape),
        dtype=np.float32,
        meta=csr_matrix((0, n_genes), dtype=np.float32),
    )


@no_type_check  # beartype cannot resolve the typing-only pandas import
def _aligned(column: pd.Series, take: np.ndarray, index: pd.Index) -> pd.Series:
    """`column` at positions `take`, missing where a position is -1, on `index`."""
    # a source file may carry its own `highly_variable`, of any type
    flag = column.name == "highly_variable" and column.dtype == bool
    fill = False if flag else np.nan
    if not flag and (take < 0).any():
        # numpy bool and int hold no missing value, and h5ad cannot write objects
        dtype = {"b": "boolean", "i": "Int64", "O": "category"}.get(column.dtype.kind)
        column = column if dtype is None else column.astype(dtype)
    return column.reset_index(drop=True).reindex(take, fill_value=fill).set_axis(index)


def _rows(values: np.ndarray, take: np.ndarray) -> np.ndarray:
    """Rows of `values` in the order of `take`, NaN where `take` is -1."""
    out = values[take]
    out[take < 0] = np.nan
    return out


##########
# Public #
##########


@no_type_check  # beartype cannot resolve the typing-only anndata import
def to_anndata(
    sc: SingleCells | SingleCellsSubset,
    *,
    assay: Literal["raw", "norm"] = "norm",
    layers: Mapping[str, Literal["raw", "norm"]] | None = None,
    genes: Selection | None = None,
    cells: Selection | None = None,
    lazy: bool = False,
) -> AnnData:
    """Build a scanpy-ready `anndata.AnnData` from an experiment.

    Holds what `save_zarr` writes and equals what `anndata.read_zarr` returns
    for it: the kept cells in ascending store order, `X` (log1p by default,
    as scanpy expects, with `uns["log1p"]` set), `layers["counts"]` raw, the
    obs / var tables and the cached embeddings and graph that still match
    the cells. Highly variable genes are marked in `var`, and integer
    `leiden*` / `louvain*` obs columns come out as categories. Needs the
    `anndata` extra: `pip install "bixverse[anndata]"`.

    The object is built in memory straight from the store, without a
    temporary file. To keep memory low for a large experiment, pass `genes=`,
    `lazy=True`, or use `convert` to write the file and open it with anndata.

    With `lazy=True`, `X` and the layers are dask arrays of sparse blocks that
    read the store when computed. Good for slicing and for scanpy functions
    that accept dask arrays; call `.to_memory()` for anything else, plain
    `X.sum()` or `X.mean()` included. They read in this process (dask's
    default threaded scheduler).

    Args:
        sc: The experiment or a subset of it.
        assay: Which counts go into `X`: `"norm"` (log1p, the scanpy
            convention) or `"raw"`.
        layers: Extra layers as `{name: "raw" | "norm"}`. `None` is the
            scanpy convention, `{"counts": "raw"}` for `assay="norm"` and no
            layers for `assay="raw"`; `{}` writes none.
        genes: 0-based store indices or ids of the genes to keep, in the
            column order wanted. `None` keeps every gene.
        cells: 0-based store indices or ids of the cells to keep. Rows stay
            in store order and filtered-out cells are not brought back.
            Anything short of every kept cell drops the graph.
        lazy: Read the counts when computed instead of now.

    Returns:
        The AnnData object.

    Raises:
        ImportError: If anndata (or dask, for `lazy`) is not installed.
        ValueError: If `genes` repeats an entry or `cells` leaves no cell.

    Examples:
        >>> adata = bv.io.to_anndata(sc)
        >>> sc_hvg = bv.io.to_anndata(sc, genes=hvg_ids, layers={})
    """
    try:
        import anndata as ad
        from scipy.sparse import csr_matrix

        if lazy:
            import dask.array  # noqa: F401
    except ImportError as e:
        raise ImportError(
            "to_anndata needs anndata and scipy (dask too for lazy=True): "
            "pip install 'bixverse[anndata]'"
        ) from e

    layer_map = _resolve_layers(assay, layers)
    idx, obs, var, gene_idx, obsm, varm, obsp, uns = _prepare_export(
        sc, assay=assay, genes=genes, cells=cells
    )

    def counts(layer):
        if lazy:
            return _lazy_counts(sc, idx, gene_idx, layer)
        return get_counts(sc, cells=idx, genes=gene_idx, layer=layer).scipy_csr()

    # one matrix each: sharing index arrays would let an in-place edit of one
    # layer corrupt the others
    x = counts(assay)
    mats = {name: counts(layer) for name, layer in layer_map.items()}
    n = x.shape[0]
    return ad.AnnData(
        X=x,
        obs=_table(_ids(obs), _encode(obs)),
        var=_table(_ids(var), _encode(var)),
        layers=mats,
        obsm=obsm,
        varm=varm,
        obsp={k: csr_matrix(v, shape=(n, n)) for k, v in obsp.items()},
        uns=uns,
    )


@no_type_check  # beartype cannot resolve the typing-only anndata import
def add_to_anndata(sc: SingleCells | SingleCellsSubset, adata: AnnData) -> None:
    """Put the results of an experiment on an AnnData object you already have.

    Cells are matched by id (`adata.obs_names` against `cell_id`), genes by
    id (`adata.var_names` against `gene_id`). Added are what `to_anndata`
    would carry in obs, var, `obsm`, `varm`, `obsp` and `uns["neighbors"]`;
    `X` and the layers are left as they are. Cells and genes the experiment
    does not have (filtered-out cells among them) get missing values. The
    graph is added only when `adata` holds exactly the kept cells. Nothing
    `adata` already has is replaced: those entries are named in a warning, so
    delete one first to refresh it (`X_pca` and `PCs` together).

    Args:
        sc: The experiment or a subset of it.
        adata: The object to add to, changed in place.

    Raises:
        ValueError: If ids repeat, or no cell of `adata` is in the experiment.

    Examples:
        >>> bv.io.add_to_anndata(sc, adata)
        >>> scanpy.pl.umap(adata, color="leiden_clustering")
    """
    _, obs, var, _, obsm, varm, obsp, uns = _prepare_export(sc, assay="raw", genes=None)
    obs = _table(_ids(obs), _encode(obs))
    var = _table(_ids(var), _encode(var))
    ids = (adata.obs_names, adata.var_names, obs.index, var.index)
    if not all(index.is_unique for index in ids):
        raise ValueError("cell and gene ids must be unique on both sides")
    rows = obs.index.get_indexer(adata.obs_names)
    cols = var.index.get_indexer(adata.var_names)
    if (rows < 0).all():
        raise ValueError(
            "no cell of adata is in the experiment: obs_names must hold its cell ids"
        )
    kept: list[str] = []

    def free(slot: str, key: str) -> bool:
        if key not in getattr(adata, slot):
            return True
        kept.append(f"{slot}['{key}']")
        return False

    # scores and loadings are one result: never pair ours with the caller's
    theirs = [("obsm", "X_pca"), ("varm", "PCs")]
    theirs = [(slot, key) for slot, key in theirs if key in getattr(adata, slot)]
    if theirs:
        kept += [f"{slot}['{key}']" for slot, key in theirs]
        obsm.pop("X_pca", None)
        varm.pop("PCs", None)

    tables = [("obs", obs, rows)]
    matrices = [("obsm", obsm, rows)]
    if (cols >= 0).any():
        tables.append(("var", var, cols))
        matrices.append(("varm", varm, cols))
    else:
        warnings.warn(
            "no gene of adata is in the experiment, adding cell results only",
            stacklevel=2,
        )

    for slot, frame, take in tables:
        # the loader snake_cased these names, so `cellType` is our `cell_type`
        names = list(map(str, getattr(adata, slot).columns))
        have = dict(zip(_bixverse.snake_case(names), names, strict=True))
        # results named with capitals (`Leiden_2`) are not snake_cased
        have.update(zip(names, names, strict=True))
        for name in frame.columns:
            if name in have:
                kept.append(f"{slot}['{have[name]}']")
                continue
            target = getattr(adata, slot)
            target[name] = _aligned(frame[name], take, target.index)
    for slot, values, take in matrices:
        for key, value in values.items():
            if free(slot, key):
                getattr(adata, slot)[key] = _rows(value, take)

    # a graph means something only over exactly the cells it was built on
    if obsp and len(rows) == len(obs) and (rows >= 0).all():
        from scipy.sparse import csr_matrix

        for key, value in obsp.items():
            if free("obsp", key):
                graph = csr_matrix(value, shape=(len(obs), len(obs)))
                adata.obsp[key] = graph[rows][:, rows]
                if free("uns", "neighbors"):
                    adata.uns["neighbors"] = uns["neighbors"]
    if kept:
        warnings.warn(
            f"left what adata already has: {', '.join(kept)}",
            stacklevel=2,
        )


@beartype
def convert(
    directory: Path | str,
    out: Path | str,
    *,
    format: Literal["h5ad", "zarr"] | None = None,
    assay: Literal["raw", "norm"] = "norm",
    layers: Mapping[str, Literal["raw", "norm"]] | None = None,
    genes: Selection | None = None,
    chunk_size: int = 10_000,
    overwrite: bool = True,
    verbose: Verbose = True,
) -> Path:
    """Convert a saved experiment directory to an h5ad file or Zarr store.

    Opens the directory with `load_existing` (so the saved cell filter and
    cache come along) and writes it with `save_h5ad` or `save_zarr`, without
    building anything in memory.

    Args:
        directory: The experiment directory.
        out: File or directory to write. A `.h5ad` or `.zarr` suffix picks
            the format when `format` is `None`.
        format: `"h5ad"` or `"zarr"`; `None` reads it from the suffix of
            `out`.
        assay: Which counts go into `X`: `"norm"` (log1p, the scanpy
            convention) or `"raw"`.
        layers: Extra layers as `{name: "raw" | "norm"}`. `None` is the
            scanpy convention; `{}` writes none.
        genes: 0-based store indices or ids of the genes to keep, in the
            column order wanted. `None` keeps every gene.
        chunk_size: Cells per streaming batch.
        overwrite: Replace an existing output.
        verbose: `0` (`False`) silent, `1` (`True`) progress, `2` extra detail.

    Returns:
        The written path.

    Raises:
        FileExistsError: If `out` exists and `overwrite` is false.
        ValueError: If `format` is `None` and `out` has another suffix.

    Examples:
        >>> bv.io.convert("experiments/demo", "demo.h5ad")
        >>> bv.io.convert("experiments/demo", "demo.zarr", assay="raw", layers={})
    """
    out = Path(out).expanduser()
    fmt = format or {".h5ad": "h5ad", ".zarr": "zarr"}.get(out.suffix)
    if fmt is None:
        raise ValueError(
            f"Cannot tell the format from the suffix {out.suffix!r}: "
            "name the output .h5ad or .zarr, or pass format."
        )
    save = save_h5ad if fmt == "h5ad" else save_zarr
    return save(
        load_existing(directory),
        out,
        assay=assay,
        layers=layers,
        genes=genes,
        chunk_size=chunk_size,
        overwrite=overwrite,
        verbose=verbose,
    )
