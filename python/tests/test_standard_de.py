"""`bv.st.pseudobulk_de` and `bv.st.nebula` against the explicit `bv.de` route."""

import dataclasses

import numpy as np
import polars as pl
import pytest

import bixverse as bv
from bixverse._core import standard_de
from bixverse.params import EdgerQlParams, MinQualityParams, SyntheticDataParams

COMPARE = ("stim", "stim", "ctrl")
PAIRED = {"sample_key": ["donor", "stim"], "design": "~ donor + stim"}


@pytest.fixture(scope="module")
def sc(tmp_path_factory):
    """Six donors as integers, each seen in both conditions; group `c` holds
    control cells only."""
    data = bv.io.generate_single_cell_test_data(
        SyntheticDataParams(n_cells=1200, n_genes=80), seed=5
    )
    row = pl.int_range(pl.len())
    stim = row // 6 % 2 == 1
    obs = data.obs.with_columns(
        donor=row % 6 + 1,
        stim=pl.when(stim).then(pl.lit("stim")).otherwise(pl.lit("ctrl")),
        age=(row % 6 * 7 % 5).cast(pl.Float64),
        pop=pl.when(row < 500)
        .then(pl.lit("a"))
        .when((row >= 1000) & ~stim)
        .then(pl.lit("c"))
        .otherwise(pl.lit("b")),
    )
    obs = obs.with_columns(run=pl.format("{}-{}", "donor", "stim"))
    return bv.io.load_csr(
        tmp_path_factory.mktemp("standard") / "sc",
        data.counts,
        obs,
        data.var.with_columns(symbol=pl.format("S{}", pl.int_range(pl.len()))),
        qc=MinQualityParams(min_unique_genes=1, min_lib_size=1, min_cells=1),
    )


def by_hand(sc, pop=None, donors=True):
    """The explicit route: cell lists, a design matrix, `pseudobulk_dge`."""
    obs = sc.obs(filtered=True)
    if pop is not None:
        obs = obs.filter(pl.col("pop") == pop)
    cells, rows = {}, []
    for d in range(1, 7):
        for s in ("ctrl", "stim"):
            of = obs.filter((pl.col("donor") == d) & (pl.col("stim") == s))
            cells[f"{d}{s}"] = of["cell_id"].to_list()
            dummies = [float(d == k) for k in range(2, 7)] if donors else []
            rows.append([1.0, *dummies, float(s == "stim")])
    return bv.de.pseudobulk_dge(sc, cells, np.array(rows), verbose=False)


def same(res, ref):
    """Equal up to the names of the columns."""
    ref = ref.rename({"feature_id": "gene_id", "log_fc": "log2_fc"})
    assert res.select(ref.columns).equals(ref)


def test_an_integer_design_column_is_a_slope_and_says_so(sc):
    with pytest.warns(UserWarning, match="donor: an integer column"):
        bv.st.pseudobulk_de(
            sc, "run", compare=COMPARE, design="~ donor + stim", verbose=False
        )


def test_compare_may_be_a_list_of_three(sc):
    res = bv.st.pseudobulk_de(sc, **PAIRED, compare=list(COMPARE), verbose=False)
    same(res, by_hand(sc))
    with pytest.raises(ValueError, match="column, level, reference"):
        bv.st.pseudobulk_de(sc, **PAIRED, compare=["stim", "stim"])


def test_pseudobulk_de_is_pseudobulk_dge(sc):
    before, state = sc.obs(), repr(sc)
    res = bv.st.pseudobulk_de(sc, **PAIRED, compare=COMPARE, verbose=False)
    same(res, by_hand(sc))
    assert res["n_samples_level"].unique().to_list() == [6]
    assert sc.obs().equals(before) and repr(sc) == state


def test_pseudobulk_de_design_is_explicit_about_pairing(sc):
    with pytest.raises(ValueError, match="donor are seen in both"):
        bv.st.pseudobulk_de(sc, ["donor", "stim"], compare=COMPARE)
    res = bv.st.pseudobulk_de(
        sc, ["donor", "stim"], compare=COMPARE, design="~ stim", verbose=False
    )
    same(res, by_hand(sc, donors=False))


def test_pseudobulk_de_tests_the_named_level(sc):
    res = bv.st.pseudobulk_de(sc, **PAIRED, compare=COMPARE, verbose=False)
    first = bv.st.pseudobulk_de(
        sc,
        ["donor", "stim"],
        compare=COMPARE,
        design="~ stim + donor",
        verbose=False,
    )
    flipped = bv.st.pseudobulk_de(
        sc, **PAIRED, compare=("stim", "ctrl", "stim"), verbose=False
    )
    np.testing.assert_allclose(res["log2_fc"], first["log2_fc"], atol=1e-4)
    np.testing.assert_allclose(res["log2_fc"], -flipped["log2_fc"], atol=1e-4)
    np.testing.assert_allclose(res["p_value"], flipped["p_value"], rtol=1e-3)


def test_pseudobulk_de_per_group_skips_a_one_condition_group(sc):
    with pytest.warns(UserWarning, match="Skipped c: 0 'stim' and 6 'ctrl'"):
        res = bv.st.pseudobulk_de(
            sc, **PAIRED, compare=COMPARE, groupby="pop", verbose=False
        )
    assert res["group"].unique(maintain_order=True).to_list() == ["a", "b"]
    for pop in ("a", "b"):
        same(res.filter(pl.col("group") == pop), by_hand(sc, pop))


def test_pseudobulk_de_on_a_subset(sc):
    sub = bv.SingleCellsSubset(sc, "pop", "a")
    res = bv.st.pseudobulk_de(sub, **PAIRED, compare=COMPARE, verbose=False)
    same(res, by_hand(sc, "a"))


def test_pseudobulk_de_sees_pairing_behind_another_key(sc):
    """`run` differs by condition, so only `donor` shows the pairing."""
    with pytest.raises(ValueError, match="donor are seen in both"):
        bv.st.pseudobulk_de(sc, ["donor", "run"], compare=COMPARE)


def test_pseudobulk_de_skips_a_group_without_testable_genes(sc):
    obs = sc.obs(filtered=True)
    top = []
    for pop in ("a", "b"):
        of = obs.filter(pl.col("pop") == pop).partition_by("donor", "stim")
        pb = bv.de.get_pseudobulked(
            sc, {str(i): x["cell_id"].to_list() for i, x in enumerate(of)}
        )
        top.append(float(pb.counts.mean(axis=0).max()))
    assert top[0] < top[1]
    params = EdgerQlParams(min_mean=sum(top) / 2)
    with pytest.warns(UserWarning, match="a: .*No genes survived"):
        res = bv.st.pseudobulk_de(
            sc, **PAIRED, compare=COMPARE, groupby="pop", edger_params=params
        )
    assert res["group"].unique().to_list() == ["b"]


def test_pseudobulk_de_drops_small_samples(sc):
    n = sc.obs(filtered=True).group_by("donor", "stim").len()["len"].max()
    with pytest.raises(ValueError, match="Nothing can be tested"):
        bv.st.pseudobulk_de(sc, **PAIRED, compare=COMPARE, min_cells=n + 1)


@pytest.mark.parametrize(
    ("kwargs", "match"),
    [
        ({"compare": ("stim", "x", "ctrl")}, "not in 'stim'"),
        ({"compare": ("stim", "ctrl", "ctrl")}, "two different levels"),
        ({"design": "~ donor"}, "does not hold 'stim'"),
        ({"sample_key": "donor"}, "vary within a sample"),
        ({"compare": ("age", "1", "2"), "design": "~ age"}, "numeric"),
        ({"compare": ("nope", "a", "b"), "design": "~ nope"}, "Not found"),
        ({"design": "~ donor + age + stim"}, "rank deficient"),
    ],
)
def test_pseudobulk_de_refuses(sc, kwargs, match):
    with pytest.raises(ValueError, match=match):
        bv.st.pseudobulk_de(sc, **{**PAIRED, "compare": COMPARE, **kwargs})


def test_pseudobulk_de_tells_samples_from_subjects(sc):
    kwargs = {"compare": COMPARE, "verbose": False}
    # two samples per donor and condition are not two donors
    split = {"sample_key": ["donor", "stim", "half"], "design": "~ donor + stim"}
    row = pl.col("cell_idx").cast(pl.Int64)
    sc.add_obs(sc.obs().select("cell_idx", half=pl.format("h{}", row // 12 % 2)))
    with pytest.warns(UserWarning, match="Some 'donor' have several samples"):
        res = bv.st.pseudobulk_de(sc, **split, subject_key="donor", **kwargs)
    assert res["n_samples_level"][0] == 12 and res["n_subjects_level"][0] == 6
    with pytest.raises(ValueError, match="6 'stim' and 6 'ctrl' subjects, needs 7"):
        bv.st.pseudobulk_de(sc, **split, subject_key="donor", min_subjects=7, **kwargs)
    with pytest.raises(ValueError, match="6 'stim' and 6 'ctrl' samples, needs 7"):
        bv.st.pseudobulk_de(sc, **PAIRED, min_subjects=7, **kwargs)
    # the pairing is seen through the subject, and the subject is one per sample
    with pytest.raises(ValueError, match="donor are seen in both"):
        bv.st.pseudobulk_de(sc, "run", subject_key="donor", **kwargs)
    with pytest.raises(ValueError, match="donor vary within a sample"):
        bv.st.pseudobulk_de(sc, ["stim", "half"], subject_key="donor", **kwargs)


def test_pseudobulk_de_takes_the_subject_from_the_sample_key(sc):
    kwargs = {"compare": COMPARE, "verbose": False}
    plain = bv.st.pseudobulk_de(sc, **PAIRED, **kwargs)
    res = bv.st.pseudobulk_de(
        sc,
        sample_key=["donor", "stim"],
        subject_key="donor",
        design="~ donor + stim",
        **kwargs,
    )
    assert res.select(plain.columns).equals(plain)
    counts = res.select("n_subjects_level", "n_subjects_reference").unique()
    assert counts.rows() == [(6, 6)]
    with pytest.raises(ValueError, match="donor are seen in both"):
        bv.st.pseudobulk_de(sc, ["donor", "stim"], subject_key="donor", **kwargs)


@pytest.mark.parametrize("de", [bv.st.pseudobulk_de, bv.st.nebula])
@pytest.mark.parametrize("name", ["min_cells", "min_subjects"])
def test_de_wants_positive_minimums(sc, de, name):
    with pytest.raises(ValueError, match="must be at least 1"):
        de(sc, "donor", compare=COMPARE, **{name: 0})


def test_de_results_carry_the_gene_name(sc):
    names = dict(sc.var().select("gene_id", "symbol").rows())
    pb = bv.st.pseudobulk_de(sc, **PAIRED, compare=COMPARE, verbose=False)
    neb = bv.st.nebula(sc, "donor", compare=COMPARE, verbose=False)
    for res in (pb, neb):
        assert res["gene_name"].to_list() == [names[g] for g in res["gene_id"]]
        assert res.columns[:2] == ["gene_id", "gene_name"]


def test_a_repeated_gene_id_adds_no_rows(sc, tmp_path):
    """The name is NULL when the copies differ in it, kept when they agree."""
    var = sc.var().select("gene_id", "symbol")
    first = var["gene_id"][0]
    row = pl.int_range(pl.len())
    ids = pl.when(row == 1).then(pl.lit(first)).otherwise("gene_id")
    ids = pl.when(row == 3).then(pl.lit(var["gene_id"][2])).otherwise(ids)
    symbol = pl.when(row == 3).then(pl.lit("S2")).otherwise("symbol")
    with pytest.warns(UserWarning, match="gene ids are not unique"):
        twin = bv.io.load_csr(
            tmp_path / "twin",
            bv.get_counts(sc).scipy_csr(),
            sc.obs().select("cell_id", "pop"),
            var.with_columns(gene_id=ids, symbol=symbol),
            qc=MinQualityParams(min_unique_genes=1, min_lib_size=1, min_cells=1),
        )
    res = bv.st.markers(twin, "pop", verbose=False)
    assert res.drop("gene_name").equals(
        bv.de.find_all_markers(twin, "pop", verbose=False)
    )
    names = dict(res.select("gene_id", "gene_name").rows())
    assert names[first] is None
    assert names[var["gene_id"][2]] == "S2"


##########
# NEBULA #
##########


@pytest.mark.filterwarnings("ignore:Skipped c")
@pytest.mark.parametrize("compare", [COMPARE, ("stim", "ctrl", "stim")])
def test_nebula_is_the_explicit_nebula(sc, compare):
    before, state = sc.obs(), repr(sc)
    res = bv.st.nebula(sc, "donor", compare=compare, groupby="pop", verbose=False)
    assert res["group"].unique(maintain_order=True).to_list() == ["a", "b"]
    sign = 1 if compare == COMPARE else -1
    for (pop,), ours in res.group_by("group"):
        cells = before.filter(pl.col("pop") == pop)["cell_id"].to_list()
        ref = bv.de.nebula(
            sc, "donor", "~ stim", coef="stimstim", cells_to_use=cells, verbose=False
        ).results
        assert ours["gene_id"].equals(ref["gene_id"])
        np.testing.assert_allclose(
            ours["log2_fc"], sign * ref["log_fc"] / np.log(2), rtol=1e-6
        )
        np.testing.assert_allclose(ours["p_value"], ref["p_value"], rtol=1e-6)
        np.testing.assert_allclose(ours["fdr"], ref["fdr"], rtol=1e-6)
        kept = ["subject_overdispersion", "cell_overdispersion", "convergence"]
        assert ours[[*kept, "sigma_at_bound"]].equals(ref[[*kept, "sigma_at_bound"]])
    assert sc.obs().equals(before) and repr(sc) == state


def test_nebula_keeps_populations_apart_when_barcodes_repeat(sc, tmp_path):
    """The same cells under barcodes that repeat between the populations."""
    obs = sc.obs().drop("cell_idx", "to_keep", "lib_size", "nnz")
    barcodes = pl.format("bc{}", pl.int_range(pl.len()).over("pop"))
    with pytest.warns(UserWarning, match="cell ids are not unique"):
        twin = bv.io.load_csr(
            tmp_path / "twin",
            bv.get_counts(sc).scipy_csr(),
            obs.with_columns(cell_id=barcodes),
            sc.var().select("gene_id", "symbol"),
            qc=MinQualityParams(min_unique_genes=1, min_lib_size=1, min_cells=1),
        )
    args = {"compare": COMPARE, "groupby": "pop", "verbose": False}
    with pytest.warns(UserWarning, match="Skipped c"):
        want = bv.st.nebula(sc, "donor", **args)
    with pytest.warns(UserWarning, match="Skipped c"):
        assert bv.st.nebula(twin, "donor", **args).equals(want)
    with pytest.raises(ValueError, match="ambiguous"):
        bv.de.nebula(twin, "donor", "~ stim", cells_to_use=["bc0"])


def test_nebula_counts_subjects(sc):
    kwargs = {"groupby": "pop", "verbose": False}
    with pytest.warns(UserWarning, match="Skipped c: 0 'stim' and 6 'ctrl' subjects"):
        res = bv.st.nebula(sc, "donor", compare=COMPARE, **kwargs)
    assert res["n_subjects_level"].unique().to_list() == [6]
    with pytest.raises(ValueError, match="6 'stim' and 6 'ctrl' subjects, needs 7"):
        bv.st.nebula(sc, "donor", compare=COMPARE, min_subjects=7, **kwargs)
    # `run` is one condition each: a comparison between subjects
    with pytest.warns(UserWarning, match=r"more than 30 subjects .*\(All cells: 12\)"):
        bv.st.nebula(sc, "run", compare=COMPARE, verbose=False)


def test_nebula_offset_is_per_cell_in_obs_order(sc, monkeypatch):
    passed = {}
    real = standard_de.de_nebula

    def spy(*args, **kwargs):
        passed.update(kwargs)
        return real(*args, **kwargs)

    monkeypatch.setattr(standard_de, "de_nebula", spy)
    bv.st.nebula(sc, "donor", compare=COMPARE, verbose=False)
    assert passed["offset"] is None
    bv.st.nebula(sc, "donor", compare=COMPARE, offset="adjusted", verbose=False)
    obs = sc.obs(filtered=True)
    assert passed["cells_to_use"].tolist() == obs["cell_idx"].to_list()
    factor = obs.with_columns(f=pl.Series(passed["offset"]) / pl.col("lib_size"))
    per = factor.group_by("donor", "stim").agg(
        pl.col("f").first(), spread=pl.col("f").max() - pl.col("f").min()
    )
    assert per["spread"].max() < 1e-9 and per["f"].n_unique() == 12
    # the factor of a sample is the median ratio of its pseudobulk
    cells = obs.group_by("donor", "stim", maintain_order=True).agg("cell_idx")
    groups = {str(i): x.to_numpy() for i, x in enumerate(cells["cell_idx"])}
    counts = bv.de.get_pseudobulked(sc, groups, verbose=False).counts
    want = cells.with_columns(
        want=standard_de._median_ratio(counts, (counts > 0).all(axis=0))
    ).join(per, on=["donor", "stim"])
    np.testing.assert_allclose(want["f"], want["want"], rtol=1e-9)


def test_median_ratio_ignores_one_dominating_gene():
    a = np.arange(10.0, 60.0)
    b = 2 * a
    b[0] *= 1000
    counts = np.stack([a, b])
    size = counts.sum(axis=1) * standard_de._median_ratio(
        counts, (counts > 0).all(axis=0)
    )
    assert size[1] / size[0] == pytest.approx(2)


def test_nebula_returns_failed_fits_as_they_are(sc, monkeypatch):
    real, ref = standard_de.de_nebula, {}

    def broken(*args, **kwargs):
        res = real(*args, **kwargs)
        table = res.results.with_columns(
            convergence=pl.when(pl.int_range(pl.len()) < 2)
            .then(-25)
            .otherwise("convergence")
        )
        ref["table"] = table
        return dataclasses.replace(res, results=table)

    monkeypatch.setattr(standard_de, "de_nebula", broken)
    with pytest.warns(UserWarning, match=r"2 fit\(s\) did not converge well"):
        res = bv.st.nebula(sc, "donor", compare=COMPARE, verbose=False)
    for c in ("p_value", "fdr", "convergence"):
        assert res[c].to_list() == ref["table"][c].to_list()


@pytest.fixture
def fresh(tmp_path):
    """Builds the same experiment anew, with four `mt-` genes and two batches.
    `mask` turns the counts into others first."""
    data = bv.io.generate_single_cell_test_data(
        SyntheticDataParams(n_cells=600, n_genes=200), seed=7
    )
    row = pl.int_range(pl.len())
    obs = data.obs.with_columns(
        batch=pl.when(row % 2 == 0).then(pl.lit("x")).otherwise(pl.lit("y"))
    )
    var = data.var.with_columns(
        symbol=pl.when(row < 4).then(pl.format("mt-{}", row)).otherwise(pl.lit("g"))
    )

    def build(name, mask=lambda x: x):
        return bv.io.load_csr(
            tmp_path / name,
            mask(data.counts),
            obs,
            var,
            qc=MinQualityParams(min_unique_genes=1, min_lib_size=1, min_cells=1),
        )

    return build


def test_nebula_names_the_level_among_three_and_a_covariate(fresh):
    sc = fresh("three")
    row = pl.col("cell_idx").cast(pl.Int64)
    sc.add_obs(
        sc.obs().select(
            "cell_idx",
            donor=row % 12,
            dose=(row % 12 % 3).replace_strict({0: "high", 1: "low", 2: "none"}),
            x=(row * 7 % 11).cast(pl.Float64),
        )
    )
    ours = bv.st.nebula(
        sc,
        "donor",
        compare=("dose", "none", "low"),
        design="~ batch + dose + x",
        verbose=False,
    )
    ref = bv.de.nebula(
        sc, "donor", "~ batch + dose + x", contrast=[0, 0, -1, 1, 0], verbose=False
    ).results
    np.testing.assert_allclose(ours["log2_fc"], ref["log_fc"] / np.log(2), rtol=1e-9)


def test_nebula_with_unusable_genes(fresh):
    def edit(counts):
        counts = counts.scipy_csr().tolil()
        counts[::4, 0] = 0  # in every cell of `ctrl`, first population
        counts[1::4, 0] = 0
        counts[300:, 1] = 0  # in the whole second population
        return counts.tocsr()

    sc = fresh("edit", edit)
    row = pl.col("cell_idx").cast(pl.Int64)
    sc.add_obs(
        sc.obs().select(
            "cell_idx",
            donor=row % 4 // 2 * 4 + row // 4 % 4,
            stim=pl.when(row % 4 < 2).then(pl.lit("ctrl")).otherwise(pl.lit("stim")),
            pop=pl.when(row < 300).then(pl.lit("a")).otherwise(pl.lit("b")),
        )
    )
    kwargs = {"compare": COMPARE, "groupby": "pop", "verbose": False}
    first = sc.gene_ids()[:2].tolist()
    res = bv.st.nebula(sc, "donor", genes_to_use=first, **kwargs)
    flags = dict(
        res.filter(pl.col("group") == "a").select("gene_id", "one_level_only").rows()
    )
    assert flags == {first[0]: True, first[1]: False}
    with pytest.warns(UserWarning, match="Skipped b: .*passed the expression filter"):
        res = bv.st.nebula(sc, "donor", genes_to_use=first[1:], **kwargs)
    assert res["group"].to_list() == ["a"]


def test_nebula_tells_one_level_from_neither(fresh):
    """Gene 0 is seen in the reference and `none`, gene 1 in `none` only."""

    def edit(counts):
        counts = counts.scipy_csr().tolil()
        counts[::3, :2] = 0
        counts[1::3, 1] = 0
        return counts.tocsr()

    sc = fresh("neither", edit)
    row = pl.col("cell_idx").cast(pl.Int64)
    dose = (row % 3).replace_strict({0: "high", 1: "low", 2: "none"})
    sc.add_obs(sc.obs().select("cell_idx", donor=row % 12, dose=dose))
    genes = sc.gene_ids()[:3].tolist()
    res = bv.st.nebula(
        sc,
        "donor",
        compare=("dose", "high", "low"),
        genes_to_use=genes,
        verbose=False,
    )
    flags = dict(res.select("gene_id", "one_level_only").rows())
    assert flags == dict(zip(genes, (True, None, False), strict=True))


@pytest.mark.parametrize(
    ("kwargs", "match"),
    [
        ({"compare": ("stim", "x", "ctrl")}, "not in 'stim'"),
        ({"compare": ("donor", "1", "2")}, "random effect already"),
        ({"design": "~ age"}, "does not hold 'stim'"),
        ({"design": "~ stim + run"}, "saturated or rank deficient"),
        ({"min_cells": 5000}, "0 'stim' and 0 'ctrl' subjects"),
    ],
)
def test_nebula_refuses(sc, kwargs, match):
    with pytest.raises(ValueError, match=match):
        bv.st.nebula(sc, "donor", **{"compare": COMPARE, **kwargs})
