import numpy as np
import anndata as ad
import pandas as pd
import pytest
import scanpy as sc
from scipy import stats

import episcanpy as epi

ORDER = ["d0", "d1", "d2", "d3"]


def _adata(n_per=30, seed=0):
    """4 time points on a 1-D manifold; feature 0 rises, 1 falls, 2 is noise."""
    rng = np.random.default_rng(seed)
    t = np.repeat(np.arange(4), n_per)
    s = t + rng.normal(0, 0.15, t.size)
    X = np.c_[s, -s, rng.normal(size=t.size)] + rng.normal(0, 0.05, (t.size, 3))
    X = np.c_[X, rng.normal(size=(t.size, 7))]
    a = ad.AnnData(X=X.astype(np.float32))
    a.obs["day"] = [ORDER[i] for i in t]
    a.var_names = [f"f{i}" for i in range(a.n_vars)]
    return a


def _with_pt(a):
    epi.tl.set_timepoints(a, "day", ORDER)
    a.obsm["X_sig"] = np.asarray(a.X[:, :2])  # signal dims only; noise dims swamp the graph
    sc.pp.neighbors(a, n_neighbors=30, use_rep="X_sig")
    epi.tl.pseudotime(a)
    return a


def test_set_timepoints_orders_and_records_schema():
    a = _adata()
    epi.tl.set_timepoints(a, "day", ORDER)
    assert list(a.obs["day"].cat.categories) == ORDER
    assert a.obs["day"].cat.ordered
    assert a.uns["timecourse"] == {"key": "day", "order": ORDER}


def test_set_timepoints_errors():
    a = _adata()
    with pytest.raises(ValueError, match="nope"):
        epi.tl.set_timepoints(a, "nope", ORDER)
    with pytest.raises(ValueError, match="d3"):
        epi.tl.set_timepoints(a, "day", ORDER[:3])


def test_pseudotime_requires_prerequisites():
    a = _adata()
    with pytest.raises(ValueError, match="set_timepoints"):
        epi.tl.pseudotime(a)
    epi.tl.set_timepoints(a, "day", ORDER)
    with pytest.raises(ValueError, match="neighbors"):
        epi.tl.pseudotime(a)


def test_pseudotime_rejects_disconnected_graph():
    a = _adata()
    epi.tl.set_timepoints(a, "day", ORDER)
    a.obsm["X_sig"] = np.asarray(a.X[:, :2])
    sc.pp.neighbors(a, n_neighbors=15, use_rep="X_sig")  # 3 components on this fixture
    with pytest.raises(ValueError, match="components"):
        epi.tl.pseudotime(a)


def test_pseudotime_orders_time_points():
    a = _with_pt(_adata())
    m = a.obs.groupby("day", observed=True)["dpt_pseudotime"].mean()
    assert m.is_monotonic_increasing
    assert stats.spearmanr(a.obs["dpt_pseudotime"], a.obs["day"].cat.codes)[0] > 0.9


def test_pseudobulk_trend_recovers_directions():
    a = _with_pt(_adata())
    res = epi.tl.pseudobulk_trend(a, n_bins=6)
    assert res.index.tolist() == a.var_names.tolist()
    assert res.loc["f0", "rho"] > 0.9 and res.loc["f0", "delta"] > 0
    assert res.loc["f1", "rho"] < -0.9 and res.loc["f1", "delta"] < 0
    assert res.loc["f0", "padj"] < 0.05 and res.loc["f1", "padj"] < 0.05
    assert abs(res.loc["f2", "rho"]) < 0.9


def test_pseudobulk_trend_matches_scipy_spearman():
    a = _adata(seed=3)
    a.obs["pt"] = np.random.default_rng(1).uniform(size=a.n_obs)
    res = epi.tl.pseudobulk_trend(a, pseudotime_key="pt", n_bins=5, min_cells=1)
    bins = pd.qcut(a.obs["pt"], 5, labels=False)
    prof = pd.DataFrame(a.X).groupby(bins.to_numpy()).mean().to_numpy()
    pt = a.obs["pt"].groupby(bins.to_numpy()).mean().to_numpy()
    for j in (0, 2, 5):
        r, p = stats.spearmanr(prof[:, j], pt)
        np.testing.assert_allclose(res["rho"].iloc[j], r, atol=1e-9)
        np.testing.assert_allclose(res["pval"].iloc[j], p, atol=1e-9)


def test_pseudobulk_trend_group_key_and_min_cells():
    a = _with_pt(_adata())
    a.obs["donor"] = np.tile(["a", "b"], a.n_obs // 2)
    res = epi.tl.pseudobulk_trend(a, n_bins=4, group_key="donor", min_cells=3)
    assert res.loc["f0", "rho"] > 0.9
    with pytest.raises(ValueError, match="pseudo-bulk"):
        epi.tl.pseudobulk_trend(a, n_bins=4, group_key="donor", min_cells=10_000)


def test_pseudobulk_trend_keeps_methylation_fractions():
    a = _adata()
    a.X = np.clip((a.X - a.X.min()) / np.ptp(a.X), 0, 1)
    a = _with_pt(a)
    res = epi.tl.pseudobulk_trend(a, n_bins=5)
    assert (res["delta"].abs() <= 1).all()
