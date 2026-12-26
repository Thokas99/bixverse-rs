"""The AnnData export: scanpy defaults, layers, atomic writes, `to_anndata`, `convert`.

Everything here reads the output back with anndata itself (>= 0.12, Zarr v3),
so the module needs the `anndata` extra. Format-specific encoding is tested in
Rust (`round_trip.rs`) and gene selections in `test_io.py`; only the
file-versus-directory publish needs both formats here.
"""

import hashlib
import os
import subprocess
import sys
import warnings
from pathlib import Path
from typing import Literal

import numpy as np
import polars as pl
import pytest
import scipy.sparse as sp
from beartype.roar import BeartypeCallHintParamViolation

import bixverse as bv
from bixverse import atac, graph, pp
from bixverse._core import anndata_io
from bixverse.params import MinQualityParams, SyntheticDataParams

ad = pytest.importorskip("anndata")
pd = pytest.importorskip("pandas")  # anndata's own dependency; only read here

QC = MinQualityParams(min_unique_genes=1, min_lib_size=1, min_cells=1)
N_CELLS, N_GENES = 120, 40
TARGET = 1e4  # the log-CPM target size of a store, as bixverse writes it
ATAC_FIX = (
    Path(__file__).parents[2] / "crates/bixverse-atac/tests/fixtures/pbmc3k_chr22"
)

FORMATS = ["h5ad", "zarr"]


###########
# Helpers #
###########


def _save(fmt: str):
    return bv.io.save_zarr if fmt == "zarr" else bv.io.save_h5ad


def _read(fmt: str, path):
    return ad.read_zarr(path) if fmt == "zarr" else ad.read_h5ad(path)


def _tree(path: Path) -> dict[str, str]:
    """Relative path to content hash, for a file or a directory store."""
    if path.is_file():
        return {".": hashlib.sha256(path.read_bytes()).hexdigest()}
    return {
        str(p.relative_to(path)): hashlib.sha256(p.read_bytes()).hexdigest()
        for p in sorted(path.rglob("*"))
        if p.is_file()
    }


def _layer_names(a) -> list[str]:
    """Layer keys; anndata 0.14 lists an `X` alias as the key `None`."""
    return [k for k in a.layers if k is not None]


def _dense(x) -> np.ndarray:
    return x.toarray() if sp.issparse(x) else np.asarray(x)


def _lognorm(raw: np.ndarray) -> np.ndarray:
    lib = raw.sum(axis=1, keepdims=True)
    return np.log1p(raw / lib * TARGET)


def _same_uns(a, b, where: str = "uns") -> None:
    if isinstance(a, dict):
        assert a.keys() == b.keys(), where
        for k in a:
            _same_uns(a[k], b[k], f"{where}/{k}")
    elif isinstance(a, np.ndarray):
        np.testing.assert_array_equal(a, b, err_msg=where)
    else:
        assert a == b, where


def assert_equal(a, b) -> None:
    """Two AnnData objects hold the same data in every slot."""
    assert a.shape == b.shape
    pd.testing.assert_frame_equal(a.obs, b.obs)
    pd.testing.assert_frame_equal(a.var, b.var)
    for name in ("obsm", "varm", "obsp", "layers"):
        ka = {k for k in getattr(a, name) if k is not None}
        assert ka == {k for k in getattr(b, name) if k is not None}, name
        for k in ka:
            np.testing.assert_array_equal(
                _dense(getattr(a, name)[k]), _dense(getattr(b, name)[k]), err_msg=k
            )
    np.testing.assert_array_equal(_dense(a.X), _dense(b.X))
    _same_uns(dict(a.uns), dict(b.uns))


def _typed_obs(data) -> pl.DataFrame:
    """obs with every column kind the in-memory table builder has to match."""
    n = data.obs.height
    return data.obs.with_columns(
        pl.Series("tag", [f"c{i % 3}" for i in range(n)]),
        pl.Series("uniq", [f"u{i}" for i in range(n)]),
        pl.Series("name_null", [None if i == 3 else f"m{i}" for i in range(n)]),
        pl.Series("n", range(n), dtype=pl.Int64),
        pl.Series(
            "n_null", [None if i % 7 == 0 else i for i in range(n)], dtype=pl.Int64
        ),
        pl.Series("big", [2**60 + i for i in range(n)], dtype=pl.Int64),
        pl.Series("flag", [i % 2 == 0 for i in range(n)]),
        pl.Series("leiden", [i % 12 for i in range(n)], dtype=pl.Int32),
        pl.Series("flag_null", [None if i % 5 == 0 else i % 2 == 0 for i in range(n)]),
        pl.Series(
            "score",
            [
                np.nan if i == 1 else np.inf if i == 2 else -np.inf if i == 3 else i / 3
                for i in range(n)
            ],
        ),
    )


def _fail_after_writing(monkeypatch, exc: type[BaseException]) -> None:
    """Let the Rust writer finish its output, then raise `exc("injected")`."""
    real = bv._bixverse.save_h5ad

    def write_then_fail(*args, **kwargs):
        real(*args, **kwargs)
        raise exc("injected")

    monkeypatch.setattr(bv._bixverse, "save_h5ad", write_then_fail)


############
# Fixtures #
############


@pytest.fixture(scope="module")
def data():
    """A small synthetic experiment."""
    return bv.io.generate_single_cell_test_data(
        SyntheticDataParams(n_cells=N_CELLS, n_genes=N_GENES), seed=9
    )


@pytest.fixture(scope="module")
def raw(data) -> np.ndarray:
    return data.counts.scipy_csr().toarray()


@pytest.fixture(scope="module")
def sc(data, tmp_path_factory):
    """A plain experiment: no cache, so the export carries only X and the tables."""
    return bv.io.load_csr(
        tmp_path_factory.mktemp("sc") / "sc", data.counts, data.obs, data.var, qc=QC
    )


@pytest.fixture(scope="module")
def typed(data, tmp_path_factory):
    """An experiment whose obs holds every column kind."""
    sc = bv.io.load_csr(
        tmp_path_factory.mktemp("typed") / "sc",
        data.counts,
        _typed_obs(data),
        data.var,
        qc=QC,
    )
    sc._mark_clusters(["leiden"])
    return sc


@pytest.fixture(scope="module")
def analysed(tmp_path_factory):
    """An experiment with HVGs, a PCA, a kNN graph and connectivities."""
    big = bv.io.generate_single_cell_test_data(
        SyntheticDataParams(n_cells=200, n_genes=60, n_batches=1), seed=5
    )
    sc = bv.io.load_csr(
        tmp_path_factory.mktemp("an") / "an", big.counts, big.obs, big.var, qc=QC
    )
    pp.find_hvg(sc, hvg_no=40)
    pp.calculate_pca(sc, 10)
    graph.find_neighbours(sc)
    bv.io.save(sc)  # persist the cache next to the store, for `convert`
    return sc


#####################
# Scanpy convention #
#####################


@pytest.mark.parametrize("fmt", FORMATS)
def test_default_is_lognorm_x_with_raw_counts_layer(sc, raw, fmt, tmp_path):
    a = _read(fmt, _save(fmt)(sc, tmp_path / f"o.{fmt}", verbose=0))
    assert a.shape == (N_CELLS, N_GENES)
    # X is stored at reduced precision, hence the tolerance
    np.testing.assert_allclose(_dense(a.X), _lognorm(raw), rtol=1e-3, atol=1e-3)
    assert _layer_names(a) == ["counts"]
    np.testing.assert_array_equal(_dense(a.layers["counts"]), raw)
    # scanpy reads `uns.get("log1p", {}).get("base")`, `None` meaning the natural
    # log. The writer has no null encoding (`{"base": None}` would read back as
    # NaN, a real base to scanpy), so the marker is the entry with no `base`.
    assert "log1p" in a.uns
    assert a.uns["log1p"].get("base") is None


def test_raw_assay_has_raw_x_and_no_log1p(sc, raw, tmp_path):
    a = ad.read_zarr(bv.io.save_zarr(sc, tmp_path / "raw.zarr", assay="raw", verbose=0))
    np.testing.assert_array_equal(_dense(a.X), raw)
    assert _layer_names(a) == []
    assert "log1p" not in a.uns

    b = ad.read_zarr(
        bv.io.save_zarr(
            sc,
            tmp_path / "next.zarr",
            assay="raw",
            layers={"lognorm": "norm"},
            verbose=0,
        )
    )
    np.testing.assert_array_equal(_dense(b.X), raw)
    assert _layer_names(b) == ["lognorm"]
    np.testing.assert_allclose(
        _dense(b.layers["lognorm"]), _lognorm(raw), rtol=1e-3, atol=1e-3
    )


def test_layers_can_be_empty_or_custom(sc, raw, tmp_path):
    none = ad.read_zarr(
        bv.io.save_zarr(sc, tmp_path / "none.zarr", layers={}, verbose=0)
    )
    assert _layer_names(none) == []
    assert "log1p" in none.uns  # X is still log1p without the counts layer

    layers: dict[str, Literal["raw", "norm"]] = {"raw_counts": "raw", "lognorm": "norm"}
    got = ad.read_zarr(
        bv.io.save_zarr(sc, tmp_path / "own.zarr", layers=layers, verbose=0)
    )
    assert set(_layer_names(got)) == {"raw_counts", "lognorm"}
    np.testing.assert_array_equal(_dense(got.layers["raw_counts"]), raw)
    np.testing.assert_allclose(
        _dense(got.layers["lognorm"]), _lognorm(raw), rtol=1e-3, atol=1e-3
    )


def test_layers_must_name_raw_or_norm(sc, tmp_path):
    # two items: beartype only samples one entry of a Mapping
    bad: dict = {"counts": "raw", "x": "tpm"}
    with pytest.raises((ValueError, TypeError, BeartypeCallHintParamViolation)):
        bv.io.save_zarr(sc, tmp_path / "o.zarr", layers=bad, verbose=0)
    assert not (tmp_path / "o.zarr").exists()


def test_tfidf_x_is_not_flagged_as_log1p(tmp_path):
    barcodes = (ATAC_FIX / "cells.txt").read_text().split()
    x = bv.io.load_atac_fragments(
        tmp_path / "atac",
        ATAC_FIX / "fragments.tsv.gz",
        peaks=ATAC_FIX / "peaks.bed",
        mode="fragment",
        barcodes=barcodes,
        verbose=0,
    )
    atac.run_tfidf(x)
    a = ad.read_zarr(bv.io.save_zarr(x, tmp_path / "o.zarr", verbose=0))
    assert a.shape == (len(barcodes), 1883)
    assert "log1p" not in a.uns  # scanpy would treat TF-IDF values as log1p


###################
# Slots and files #
###################


@pytest.mark.parametrize("fmt", FORMATS)
def test_pca_and_neighbours_reach_the_slots_without_warnings(analysed, fmt, tmp_path):
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        a = _read(fmt, _save(fmt)(analysed, tmp_path / f"o.{fmt}", verbose=0))
    c = analysed.cache
    assert c.pca_factors is not None and c.connectivities is not None
    n = analysed.n_cells
    np.testing.assert_allclose(a.obsm["X_pca"], c.pca_factors, rtol=1e-5, atol=1e-6)
    assert a.varm["PCs"].shape == (analysed.n_genes, c.pca_factors.shape[1])
    g = a.obsp["connectivities"]
    assert g.shape == (n, n)
    np.testing.assert_allclose(
        _dense(g), c.connectivities.scipy_csr().toarray(), rtol=1e-5, atol=1e-7
    )
    assert a.uns["neighbors"]["connectivities_key"] in a.obsp


@pytest.mark.parametrize("fmt", FORMATS)
def test_overwrite_false_refuses_and_true_replaces(sc, raw, fmt, tmp_path):
    out = _save(fmt)(sc, tmp_path / f"o.{fmt}", assay="norm", verbose=0)
    before = _tree(out)
    with pytest.raises(FileExistsError):
        _save(fmt)(sc, out, overwrite=False, verbose=0)
    assert _tree(out) == before
    _save(fmt)(sc, out, assay="raw", overwrite=True, verbose=0)
    np.testing.assert_array_equal(_dense(_read(fmt, out).X), raw)


@pytest.mark.parametrize(
    ("fmt", "exc"), [("h5ad", RuntimeError), ("zarr", KeyboardInterrupt)]
)
def test_a_failed_write_keeps_the_previous_output_and_leaves_no_temp(
    sc, fmt, exc, monkeypatch, tmp_path
):
    out = tmp_path / f"o.{fmt}"
    _fail_after_writing(monkeypatch, exc)
    with pytest.raises(exc, match="injected"):
        _save(fmt)(sc, out, verbose=0)
    assert os.listdir(tmp_path) == []  # a failed first write leaves nothing

    monkeypatch.undo()
    _save(fmt)(sc, out, assay="raw", verbose=0)
    before, listing = _tree(out), sorted(os.listdir(tmp_path))
    _fail_after_writing(monkeypatch, exc)
    with pytest.raises(exc, match="injected"):
        _save(fmt)(sc, out, assay="norm", overwrite=True, verbose=0)
    monkeypatch.undo()
    assert _tree(out) == before
    assert sorted(os.listdir(tmp_path)) == listing
    _read(fmt, out)  # still opens


def test_a_failed_publish_puts_the_previous_store_back(sc, monkeypatch, tmp_path):
    out = bv.io.save_zarr(sc, tmp_path / "o.zarr", assay="raw", verbose=0)
    before = _tree(out)
    real, failed = os.replace, []

    def fail_once_onto_out(src, dst):
        if Path(dst) == out and not failed:
            failed.append(src)
            raise PermissionError("injected")
        real(src, dst)

    monkeypatch.setattr(os, "replace", fail_once_onto_out)
    with pytest.raises(PermissionError, match="injected"):
        bv.io.save_zarr(sc, out, verbose=0)
    monkeypatch.undo()
    assert _tree(out) == before
    assert os.listdir(tmp_path) == ["o.zarr"]


def test_a_directory_that_is_not_a_zarr_store_is_not_replaced(sc, tmp_path):
    d = tmp_path / "keep"
    d.mkdir()
    (d / "precious.txt").write_text("x")
    with pytest.raises(ValueError, match="not a Zarr store"):
        bv.io.save_h5ad(sc, d, verbose=0)
    assert (d / "precious.txt").read_text() == "x"


##############
# to_anndata #
##############


@pytest.mark.parametrize(
    "kwargs",
    [
        {},
        {"assay": "raw", "layers": {"lognorm": "norm"}},
        {"genes": [30, 2, 17, 5, 11]},
    ],
)
def test_to_anndata_equals_the_zarr_round_trip(analysed, kwargs, tmp_path):
    got = bv.io.to_anndata(analysed, **kwargs)
    want = ad.read_zarr(
        bv.io.save_zarr(analysed, tmp_path / "o.zarr", verbose=0, **kwargs)
    )
    assert_equal(got, want)


def test_to_anndata_builds_every_obs_dtype_as_the_file_does(typed, tmp_path):
    got = bv.io.to_anndata(typed)
    want = ad.read_zarr(bv.io.save_zarr(typed, tmp_path / "o.zarr", verbose=0))
    assert_equal(got, want)


def test_to_anndata_layers_do_not_share_index_arrays(sc):
    """An in-place structural edit of one layer must not corrupt X."""
    a = bv.io.to_anndata(sc)
    x, counts = a.X, a.layers["counts"]
    assert isinstance(x, sp.csr_matrix) and isinstance(counts, sp.csr_matrix)
    want = x.copy()
    counts.data[::3] = 0
    counts.eliminate_zeros()
    assert (want != x).nnz == 0


def test_to_anndata_without_anndata_names_the_extra(sc, monkeypatch):
    monkeypatch.setitem(sys.modules, "anndata", None)
    with pytest.raises(ImportError, match=r"bixverse\[anndata\]"):
        bv.io.to_anndata(sc)


def test_to_anndata_cells_keeps_those_rows_and_drops_the_graph(analysed):
    full = bv.io.to_anndata(analysed)
    ids = full.obs_names[[3, 7, 100]].tolist()
    for cells in ([100, 3, 7], ids[::-1]):
        got = bv.io.to_anndata(analysed, cells=cells)
        assert got.obs_names.tolist() == ids
        np.testing.assert_array_equal(_dense(got.X), _dense(full[ids].X))
        np.testing.assert_array_equal(got.obsm["X_pca"], full[ids].obsm["X_pca"])
        assert not got.obsp and "neighbors" not in got.uns


def test_to_anndata_takes_a_subset(typed):
    got = bv.io.to_anndata(bv.SingleCellsSubset(typed, "tag", "c1"))
    full = bv.io.to_anndata(typed)
    assert got.n_obs == N_CELLS // 3 and set(got.obs["tag"]) == {"c1"}
    np.testing.assert_array_equal(_dense(got.X), _dense(full[got.obs_names].X))


def test_to_anndata_lazy_equals_eager(analysed, monkeypatch):
    da = pytest.importorskip("dask.array")
    monkeypatch.setattr(anndata_io, "_LAZY_CHUNK", 7)
    want = bv.io.to_anndata(analysed, genes=[30, 2, 17])
    got = bv.io.to_anndata(analysed, genes=[30, 2, 17], lazy=True)
    assert isinstance(got.X, da.Array) and got.X.numblocks[0] > 1
    # a filter changed after the object was built must not change its rows
    monkeypatch.setattr(analysed.map, "cells_to_keep", analysed.cells_to_keep[:5])
    assert_equal(got.to_memory(), want)


def test_to_anndata_marks_highly_variable_genes(analysed):
    a = bv.io.to_anndata(analysed)
    assert a.var_names[a.var["highly_variable"]].tolist() == list(
        analysed.gene_ids(np.sort(analysed.map.hvg))
    )


def test_to_anndata_cluster_ids_are_categories_in_number_order(typed):
    col = bv.io.to_anndata(typed).obs["leiden"]
    assert col.cat.categories.tolist() == [str(i) for i in range(12)]
    assert col.astype(int).tolist() == [i % 12 for i in range(N_CELLS)]


def _clustered(tmp_path):
    """An experiment of its own, for tests that write to obs."""
    data = bv.io.generate_single_cell_test_data(
        SyntheticDataParams(n_cells=200, n_genes=60, n_batches=1), seed=5
    )
    obs = data.obs.with_columns(leiden_score=pl.int_range(pl.len()))
    sc = bv.io.load_csr(tmp_path / "sc", data.counts, obs, data.var, qc=QC)
    pp.find_hvg(sc, hvg_no=30, verbose=False)
    pp.calculate_pca(sc, no_pcs=5, verbose=False)
    graph.find_neighbours(sc, verbose=False)
    graph.find_clusters(sc, name="groups")
    return sc


def _is_category(sc, col: str) -> bool:
    return isinstance(bv.io.to_anndata(sc).obs[col].dtype, pd.CategoricalDtype)


def test_cluster_columns_are_told_by_record_not_by_name(tmp_path):
    sc = _clustered(tmp_path)
    assert _is_category(sc, "groups") and not _is_category(sc, "leiden_score")
    # the record follows a rename and a reopen, without a save
    sc.rename_obs_col("groups", "Final clusters")
    sc = bv.SingleCells(tmp_path / "sc")
    assert _is_category(sc, "Final clusters")
    # numbers written over the labels are not clusters
    sc.add_obs(pl.DataFrame({"Final clusters": np.arange(sc.n_cells)}))
    assert not _is_category(sc, "Final clusters")


def test_subsets_carry_the_cluster_record_both_ways(tmp_path):
    sc = _clustered(tmp_path)
    group = sc.obs(filtered=True)["cell_grp"][0]
    sub = bv.SingleCellsSubset(sc, "cell_grp", group)
    assert _is_category(sub, "groups")
    sub.add_obs(pl.DataFrame({"groups": np.arange(sub.n_cells)}))
    assert not _is_category(sub, "groups")

    pp.find_hvg(sub, hvg_no=30, verbose=False)
    pp.calculate_pca(sub, no_pcs=5, verbose=False)
    graph.find_neighbours(sub, verbose=False)
    graph.find_clusters(sub, name="fine")
    bv.merge_subset_obs(sc, sub, cols=["fine"], new_names=["sub_fine"], verbose=False)
    assert _is_category(sc, "sub_fine")


##################
# add_to_anndata #
##################


def _bare(a, rows, genes):
    """The caller's own object: ids and counts only, in its own order."""
    return ad.AnnData(
        X=a.layers["counts"][rows][:, genes].copy(),
        obs=pd.DataFrame(index=a.obs_names[rows]),
        var=pd.DataFrame(index=a.var_names[genes]),
    )


def test_add_to_anndata_matches_cells_and_genes_by_id(analysed):
    full = bv.io.to_anndata(analysed)
    rng = np.random.default_rng(0)
    rows, genes = rng.permutation(full.n_obs), rng.permutation(full.n_vars)
    adata = _bare(full, rows, genes)
    x = adata.X.copy()
    bv.io.add_to_anndata(analysed, adata)
    want = full[adata.obs_names, adata.var_names].copy()
    pd.testing.assert_frame_equal(adata.obs, want.obs)
    pd.testing.assert_frame_equal(adata.var, want.var)
    np.testing.assert_array_equal(adata.obsm["X_pca"], want.obsm["X_pca"])
    np.testing.assert_array_equal(adata.varm["PCs"], want.varm["PCs"])
    np.testing.assert_array_equal(
        _dense(adata.obsp["connectivities"]), _dense(want.obsp["connectivities"])
    )
    assert adata.uns["neighbors"] == {"connectivities_key": "connectivities"}
    assert "log1p" not in adata.uns
    assert (x != adata.X).nnz == 0


def test_add_to_anndata_leaves_unmatched_cells_and_genes_missing(typed, tmp_path):
    full = bv.io.to_anndata(typed)
    adata = _bare(full, np.arange(10), np.arange(5))
    adata.obs_names = [*full.obs_names[:9], "stranger"]
    adata.var_names = [*full.var_names[:4], "unknown"]
    bv.io.add_to_anndata(typed, adata)
    assert adata.obs.loc["stranger"].isna().all()
    assert adata.obs["leiden"].iloc[:9].tolist() == [str(i) for i in range(9)]
    assert adata.obs["flag"].iloc[:2].tolist() == [True, False]
    adata.write_h5ad(tmp_path / "o.h5ad")


def test_add_to_anndata_partial_cells_get_no_graph(analysed):
    full = bv.io.to_anndata(analysed)
    adata = _bare(full, np.arange(50), np.arange(full.n_vars))
    bv.io.add_to_anndata(analysed, adata)
    assert "X_pca" in adata.obsm
    assert not adata.obsp and "neighbors" not in adata.uns


def test_add_to_anndata_keeps_existing_columns(typed):
    full = bv.io.to_anndata(typed)
    adata = _bare(full, np.arange(full.n_obs), np.arange(full.n_vars))
    adata.obs["tag"] = "mine"
    adata.obs["nameNull"] = "mine"  # snake_cases to `name_null`
    with pytest.warns(UserWarning, match=r"obs\[.tag.\], obs\[.nameNull.\]"):
        bv.io.add_to_anndata(typed, adata)
    assert set(adata.obs["tag"]) == {"mine"} and "name_null" not in adata.obs


@pytest.mark.parametrize("values", [["a", "b"], [True, None]])
def test_add_to_anndata_copies_a_non_boolean_highly_variable(data, values, tmp_path):
    """A source file's own column of that name, before bixverse picked genes."""
    var = data.var.with_columns(pl.Series("highly_variable", values * (N_GENES // 2)))
    sc = bv.io.load_csr(tmp_path / "sc", data.counts, data.obs, var, qc=QC)
    adata = ad.AnnData(
        obs=pd.DataFrame(index=sc.cell_ids()),
        var=pd.DataFrame(index=[*sc.gene_ids()[:3], "unknown"]),
    )
    bv.io.add_to_anndata(sc, adata)
    assert adata.var["highly_variable"].isna().iloc[-1]
    adata.write_h5ad(tmp_path / "o.h5ad")


@pytest.mark.parametrize("slot, key", [("obsm", "X_pca"), ("varm", "PCs")])
def test_add_to_anndata_never_mixes_its_pca_with_yours(analysed, slot, key):
    full = bv.io.to_anndata(analysed)
    adata = _bare(full, np.arange(full.n_obs), np.arange(full.n_vars))
    n = adata.n_obs if slot == "obsm" else adata.n_vars
    getattr(adata, slot)[key] = np.zeros((n, 3))
    with pytest.warns(UserWarning, match=key):
        bv.io.add_to_anndata(analysed, adata)
    assert [*adata.obsm, *adata.varm] == [key]


def test_to_anndata_leaves_an_empty_cluster_column_alone(data, tmp_path):
    obs = data.obs.with_columns(pl.lit(None, pl.Int32).alias("leiden"))
    sc = bv.io.load_csr(tmp_path / "sc", data.counts, obs, data.var, qc=QC)
    sc._mark_clusters(["leiden"])
    assert bv.io.to_anndata(sc).obs["leiden"].isna().all()


def test_add_to_anndata_keeps_a_column_whose_name_has_capitals(analysed):
    graph.find_clusters(analysed, name="Leiden_2")
    full = bv.io.to_anndata(analysed)
    adata = _bare(full, np.arange(full.n_obs), np.arange(full.n_vars))
    adata.obs["Leiden_2"] = "mine"
    with pytest.warns(UserWarning, match="Leiden_2"):
        bv.io.add_to_anndata(analysed, adata)
    assert set(adata.obs["Leiden_2"]) == {"mine"}


@pytest.mark.parametrize(
    "names, match",
    [(["a", "b"], "no cell"), (["a", "a"], "unique")],
)
def test_add_to_anndata_rejects_ids_it_cannot_match(sc, names, match):
    adata = ad.AnnData(
        obs=pd.DataFrame(index=names), var=pd.DataFrame(index=sc.gene_ids()[:2])
    )
    with pytest.raises(ValueError, match=match):
        bv.io.add_to_anndata(sc, adata)


def test_import_bixverse_does_not_import_anndata_or_pandas():
    code = (
        "import sys, bixverse\n"
        "assert 'anndata' not in sys.modules and 'pandas' not in sys.modules, "
        "sorted(m for m in sys.modules if m in ('anndata', 'pandas'))"
    )
    subprocess.run([sys.executable, "-c", code], check=True)


###########
# convert #
###########


@pytest.mark.parametrize("fmt", FORMATS)
def test_convert_equals_save_on_the_opened_store(analysed, fmt, tmp_path):
    out = bv.io.convert(analysed.dir, tmp_path / f"c.{fmt}", verbose=0)
    ref = _save(fmt)(
        bv.io.load_existing(analysed.dir), tmp_path / f"r.{fmt}", verbose=0
    )
    assert Path(out) == tmp_path / f"c.{fmt}"
    assert_equal(_read(fmt, out), _read(fmt, ref))


def test_convert_format_overrides_the_suffix_and_passes_save_kwargs(sc, raw, tmp_path):
    out = bv.io.convert(
        sc.dir,
        tmp_path / "store.data",
        format="zarr",
        assay="raw",
        genes=[3, 1],
        verbose=0,
    )
    a = ad.read_zarr(out)
    assert a.shape == (N_CELLS, 2)
    np.testing.assert_array_equal(_dense(a.X), raw[:, [3, 1]])
    with pytest.raises(FileExistsError):
        bv.io.convert(sc.dir, out, format="zarr", overwrite=False, verbose=0)


def test_convert_rejects_an_unknown_suffix_without_a_format(sc, tmp_path):
    with pytest.raises(ValueError, match="format"):
        bv.io.convert(sc.dir, tmp_path / "out.csv", verbose=0)
    assert not (tmp_path / "out.csv").exists()
