"""HALS NMF: shapes, getters, guards and the meta cell twins on
synthetic data.
"""

from dataclasses import replace

import numpy as np
import polars as pl
import pytest

import bixverse as bv
from bixverse import metacells, pp
from bixverse import nmf as bvnmf
from bixverse.params import (
    BtMetacellsParams,
    MinQualityParams,
    NeighboursParams,
    NmfConsensusParams,
    NmfHalsParams,
    SyntheticDataParams,
)

QC = MinQualityParams(min_unique_genes=1, min_lib_size=1, min_cells=1)
HALS = NmfHalsParams(max_iter=60)


@pytest.fixture(scope="module")
def sc(tmp_path_factory):
    """A small synthetic experiment with HVGs, PCA and a kNN."""
    data = bv.io.generate_single_cell_test_data(
        SyntheticDataParams(n_cells=300, n_genes=60), seed=5
    )
    sc = bv.io.load_csr(
        tmp_path_factory.mktemp("nmf") / "sc", data.counts, data.obs, data.var, qc=QC
    )
    sc.set_cells_to_keep(sc.cell_ids()[5:])
    pp.find_hvg(sc, hvg_no=30)
    pp.calculate_pca(sc, 8)
    bv.graph.find_neighbours(sc, neighbours_params=NeighboursParams(k=10))
    return sc


@pytest.fixture(scope="module")
def mc(sc):
    mc = metacells.generate_bt_meta_cells(
        sc, params=BtMetacellsParams(target_no_metacells=40, k=8)
    )
    assert mc is not None
    pp.find_hvg(mc, hvg_no=30)
    return mc


def test_nmf_shapes_and_getters(sc):
    res = bvnmf.nmf(sc, 3)
    assert res.shape == (30, sc.n_cells, 3)
    assert (res.w >= 0).all() and (res.h >= 0).all()
    w = bvnmf.get_w(res)
    assert w.columns == ["gene_id", "comp_01", "comp_02", "comp_03"]
    obs = bvnmf.get_data(res)
    assert obs.columns == ["comp_01", "comp_02", "comp_03", "cell_idx"]
    assert obs["cell_idx"].to_list() == sc.cells_to_keep.tolist()
    sc.add_obs(obs)
    assert bvnmf.get_params(res)["k"] == 3
    assert repr(res).startswith("NmfResult(") and "k=3" in repr(res)


def test_nmf_is_seeded(sc):
    p = NmfHalsParams(nmf_init="random", max_iter=40)
    a = bvnmf.nmf(sc, 3, nmf_hals_params=p, seed=1)
    b = bvnmf.nmf(sc, 3, nmf_hals_params=p, seed=1)
    np.testing.assert_array_equal(a.w, b.w)
    c = bvnmf.nmf(sc, 3, nmf_hals_params=p, seed=2)
    assert not np.array_equal(a.w, c.w)


def test_nmf_needs_genes(tmp_path):
    data = bv.io.generate_single_cell_test_data(
        SyntheticDataParams(n_cells=60, n_genes=30), seed=2
    )
    sc = bv.io.load_csr(tmp_path / "sc", data.counts, data.obs, data.var, qc=QC)
    with pytest.raises(ValueError, match="No HVGs"):
        bvnmf.nmf(sc, 2)
    assert bvnmf.nmf(sc, 2, gene_ids=sc.gene_ids()[:10].tolist()).shape[0] == 10


def test_stabilised_nmf_best_run(sc):
    res = bvnmf.stabilised_nmf(sc, 3, n_runs=3, nmf_hals_params=HALS)
    assert res.w_all.shape == (30, 9)
    assert len(bvnmf.get_h(res)) == 3
    best = bvnmf.get_best_run(res)
    assert best.n_iter is None
    np.testing.assert_array_equal(best.h, res.h_per_run[res.best_idx])
    assert best.final_loss == res.losses.min()
    assert f"best_run={res.best_idx}" in repr(res)


def test_consensus_nmf_frames(sc):
    res = bvnmf.consensus_nmf(sc, 3, n_runs=4, nmf_hals_params=HALS)
    assert res.clusters.height == 12
    assert res.clusters["component_id"][0] == "run_01.comp_01"
    assert res.cluster_sizes["n"].sum() == int(res.clusters["kept"].sum())
    stab = bvnmf.get_stability(res)
    assert stab["stability"] == res.stability
    assert repr(res).startswith("ConsensusNmfResult(")


def test_consensus_nmf_guards(sc):
    with pytest.raises(ValueError, match="k must be at least 2"):
        bvnmf.consensus_nmf(sc, 1)
    with pytest.raises(ValueError, match="n_runs"):
        bvnmf.consensus_nmf(sc, 2, n_runs=1)
    with pytest.raises(ValueError, match="k_range"):
        bvnmf.nmf_k_sweep(sc, [1, 2])
    with pytest.raises(ValueError, match="k_range"):
        bvnmf.nmf_k_sweep(sc, [2, 2])


def test_k_sweep_nulls_failed_stability(sc):
    # a density filter that drops everything makes every k fail
    tight = NmfConsensusParams(density_threshold=0.0)
    with pytest.warns(UserWarning, match="consensus step failed"):
        res = bvnmf.nmf_k_sweep(
            sc, [2, 3], n_runs=3, nmf_hals_params=HALS, nmf_consensus_params=tight
        )
    assert res.frame["stability"].null_count() == 2
    assert "best_k=None" in repr(res)
    with pytest.raises(ValueError, match="density_threshold"):
        bvnmf.consensus_nmf(
            sc, 2, n_runs=3, nmf_hals_params=HALS, nmf_consensus_params=tight
        )


def test_meta_cell_twins(mc):
    res = bvnmf.nmf(mc, 3)
    assert res.source_class == "MetaCells"
    assert bvnmf.get_data(res).columns[-1] == "meta_cell_idx"
    raw = bvnmf.nmf(mc, 3, use_second_layer=False)
    assert not np.allclose(raw.w, res.w)
    sweep = bvnmf.nmf_k_sweep(mc, [2, 3], n_runs=3, nmf_hals_params=HALS)
    assert sweep.frame["k"].to_list() == [2, 3]


def _cnmf_reference(counts, usage):
    """cNMF's recipe in numpy on dense counts (cells x genes) and raw usage
    (cells x k): gene score by OLS of the z-scored TPM, TPM spectra by NNLS."""
    from scipy.optimize import nnls

    tpm = counts / counts.sum(axis=1, keepdims=True) * 1e6
    mean, sd = tpm.mean(axis=0), tpm.std(axis=0)
    z = (tpm - mean) / np.where(sd < 1e-6, np.inf, sd)
    score = np.linalg.lstsq(usage.T @ usage, usage.T @ z, rcond=None)[0]
    norm_usage = usage / usage.sum(axis=1, keepdims=True)
    spectra = np.array([nnls(norm_usage, tpm[:, g])[0] for g in range(tpm.shape[1])])
    return score.T, spectra, mean, sd


def test_spectra_score_matches_numpy_reference(sc):
    res = bvnmf.consensus_nmf(sc, 3, n_runs=4, nmf_hals_params=HALS)
    scores = bvnmf.spectra_score(sc, res, n_top_genes=5)
    assert scores.shape == (60, sc.n_cells, 3)
    counts = bv.get_counts(sc).scipy_csr().toarray().astype(np.float64)
    usage = (res.h * res.w.sum(axis=0)[:, None]).T
    score, spectra, mean, sd = _cnmf_reference(counts, usage)
    np.testing.assert_allclose(scores.gene_mean, mean, rtol=1e-9, atol=1e-9)
    np.testing.assert_allclose(scores.gene_sd, sd, rtol=1e-9, atol=1e-9)
    np.testing.assert_allclose(scores.score, score, rtol=1e-6, atol=1e-9)
    np.testing.assert_allclose(scores.tpm, spectra, rtol=1e-6, atol=1e-6)
    assert scores.top_genes.shape == (3, 5)
    for j in range(3):
        assert set(scores.top_genes[j]) == set(
            np.argsort(-score[:, j], kind="stable")[:5]
        )


def test_spectra_score_getters(sc):
    res = bvnmf.consensus_nmf(sc, 3, n_runs=4, nmf_hals_params=HALS)
    scores = bvnmf.spectra_score(sc, res, n_top_genes=4)
    frame = bvnmf.get_scores(scores)
    assert frame.columns == ["gene_id", "comp_01", "comp_02", "comp_03"]
    assert frame.height == sc.n_genes
    assert bvnmf.get_scores(scores, "tpm").drop("gene_id").to_numpy().min() >= 0
    top = bvnmf.get_top_genes(scores, n=2)
    assert top.columns == ["component", "rank", "gene_id", "score"]
    assert top.height == 6
    # the best gene of a programme has the highest score of that programme
    best = top.filter(top["rank"] == 1)
    for comp, score in zip(best["component"], best["score"], strict=True):
        assert score == frame[comp].max()
    obs = bvnmf.get_data(scores)
    assert obs.columns == ["comp_01", "comp_02", "comp_03", "cell_idx"]
    assert obs["cell_idx"].to_list() == sc.cells_to_keep.tolist()
    assert (obs.drop("cell_idx").to_numpy() >= 0).all()
    assert repr(scores).startswith("SpectraScoreResult(")


def test_spectra_score_without_refit_and_guards(sc, mc):
    res = bvnmf.consensus_nmf(sc, 3, n_runs=4, nmf_hals_params=HALS)
    scores = bvnmf.spectra_score(sc, res, refit_usage=False)
    assert scores.usage is None
    with pytest.raises(ValueError, match="refit_usage"):
        bvnmf.get_data(scores)
    before = res.h.copy()
    bvnmf.spectra_score(sc, res)
    np.testing.assert_array_equal(res.h, before)
    with pytest.raises(ValueError, match="fitted on SingleCells"):
        bvnmf.spectra_score(mc, res)
    with pytest.raises(ValueError, match="at least 1"):
        bvnmf.spectra_score(sc, res, n_top_genes=0)


def test_spectra_score_refuses_cells_that_are_not_the_fitted_ones(sc, mc):
    res = bvnmf.nmf(sc, 3, nmf_hals_params=HALS)
    other = res.cell_indices.copy()
    other[0] = other[1]
    ids = (res.cell_ids[1], *res.cell_ids[1:])
    with pytest.raises(bv.BixverseError, match="unique"):
        bvnmf.spectra_score(sc, replace(res, cell_indices=other, cell_ids=ids))
    for x in (sc, mc):
        fitted = bvnmf.nmf(x, 3, nmf_hals_params=HALS)
        renamed = replace(fitted, cell_ids=("nobody", *fitted.cell_ids[1:]))
        outside = replace(fitted, cell_indices=fitted.cell_indices + 1000)
        for bad in (renamed, outside):
            with pytest.raises(ValueError, match="not the cells"):
                bvnmf.spectra_score(x, bad)


def test_spectra_score_on_meta_cells_matches_the_store_route(mc):
    res = bvnmf.consensus_nmf(mc, 3, n_runs=4, nmf_hals_params=HALS)
    scores = bvnmf.spectra_score(mc, res, n_top_genes=5)
    assert scores.source_class == "MetaCells"
    raw = mc.raw
    counts = np.zeros(raw.shape)
    for i in range(raw.shape[0]):
        row = slice(raw.indptr[i], raw.indptr[i + 1])
        counts[i, raw.indices[row]] = raw.data[row]
    usage = (res.h * res.w.sum(axis=0)[:, None]).T
    score, _, mean, _ = _cnmf_reference(counts[res.cell_indices], usage)
    np.testing.assert_allclose(scores.gene_mean, mean, rtol=1e-6, atol=1e-6)
    np.testing.assert_allclose(scores.score, score, rtol=1e-5, atol=1e-8)
    assert "meta_cell_idx" in bvnmf.get_data(scores).columns


def test_nmf_on_a_subset_keeps_the_right_cells(sc):
    cells = sc.cells_to_keep.astype(np.uint32)
    half = ["a" if i % 2 else "b" for i in range(len(cells))]
    sc.add_obs(pl.DataFrame({"cell_idx": cells, "half": half}))
    sub = bv.SingleCellsSubset(sc, "half", "a")
    pp.find_hvg(sub, hvg_no=30)
    res = bvnmf.consensus_nmf(sub, 2, n_runs=4, nmf_hals_params=HALS)
    assert res.cell_indices.tolist() == sub.cells_to_keep.tolist()
    assert list(res.cell_ids) == sc.cell_ids()[res.cell_indices].tolist()
    assert bvnmf.spectra_score(sub, res, n_top_genes=5).cell_ids == res.cell_ids
