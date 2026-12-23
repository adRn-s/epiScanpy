from types import SimpleNamespace

import numpy as np
import pandas as pd
import anndata as ad
import pytest
from scipy.stats import mannwhitneyu

import episcanpy as epi

N = 60
PEAKS = [f"chr1:{i * 1000}-{i * 1000 + 500}" for i in range(N)]
# two methylation regions per peak, except peaks 50-54 (no region)
REG = [(i, k) for i in range(N) if not 50 <= i < 55 for k in (0, 1)]
REGIONS = [f"chr1:{i * 1000 + 50 + k * 200}-{i * 1000 + 100 + k * 200}" for i, k in REG]
# TF_LOW: peaks 0-19 (hypomethylated in cluster c1 only); TF_NULL: every 3rd peak
HITS = {0: list(range(20)), 1: list(range(0, N, 3))}


def _atac():
    a = ad.AnnData(X=np.zeros((4, N), np.float32))
    a.var_names = PEAKS
    a.uns["motif_search"] = {
        "tf_motifs": [SimpleNamespace(name="TF_LOW", base_id="M0"), SimpleNamespace(name="TF_NULL", base_id="M1")],
        "results": [{"motif_idx": m, "feature_idx": p} for m, ps in HITS.items() for p in ps],
    }
    return a


def _meth():
    rng = np.random.default_rng(0)
    peak_of = np.array([i for i, _ in REG])
    X = rng.uniform(0.6, 0.9, (6, len(REG)))
    X[:3, np.isin(peak_of, HITS[0])] = rng.uniform(0.0, 0.2, (3, int(np.isin(peak_of, HITS[0]).sum())))
    m = ad.AnnData(X=X.astype(np.float32))
    m.var_names = REGIONS
    m.obs["leiden"] = pd.Categorical(["c1"] * 3 + ["c2"] * 3)
    return m, X, peak_of


def test_hypomethylated_motif_peaks_detected_per_cluster():
    meth, X, peak_of = _meth()
    out = epi.tl.motif_methylation(_atac(), meth, cluster_key="leiden", min_peaks=5).set_index(["tf", "group"])
    low_c1 = out.loc[("TF_LOW", "c1")]
    # independent expectation: peak methylation = mean of its regions' means over c1 cells
    covered = [i for i in range(N) if not 50 <= i < 55]
    pm = np.array([X[:3][:, peak_of == i].mean() for i in covered])
    w = np.isin(covered, HITS[0])
    assert low_c1["n_with"] == 20 and low_c1["n_without"] == N - 5 - 20
    assert low_c1["delta"] == pytest.approx(pm[w].mean() - pm[~w].mean(), abs=1e-5)
    assert low_c1["pval"] == pytest.approx(mannwhitneyu(pm[w], pm[~w]).pvalue, rel=1e-4)
    assert low_c1["delta"] < -0.4 and low_c1["pval_corr_bh"] < 1e-6
    # same TF in c2 (no hypomethylation): negligible effect; unrelated TF: not significant
    assert abs(out.loc[("TF_LOW", "c2"), "delta"]) < 0.05
    assert out.loc[("TF_NULL", "c1"), "pval_corr_bh"] > 0.05


def test_sorted_by_pval_and_all_group_default():
    meth, *_ = _meth()
    out = epi.tl.motif_methylation(_atac(), meth, min_peaks=5)
    assert set(out["group"]) == {"all"}
    assert out["pval"].is_monotonic_increasing
    assert out.iloc[0]["tf"] == "TF_LOW"


def test_peaks_without_methylation_overlap_are_dropped():
    meth, *_ = _meth()
    a = _atac()
    a.uns["motif_search"]["results"] = [{"motif_idx": 0, "feature_idx": p} for p in range(50, 55)] + [
        {"motif_idx": 0, "feature_idx": p} for p in range(5)
    ]
    out = epi.tl.motif_methylation(a, meth, min_peaks=5)
    assert out.loc[out["tf"] == "TF_LOW", "n_with"].iloc[0] == 5  # hits 50-54 not counted


def test_min_peaks_skips_and_errors():
    meth, *_ = _meth()
    assert epi.tl.motif_methylation(_atac(), meth, min_peaks=40).empty
    with pytest.raises(ValueError, match="search_motifs"):
        epi.tl.motif_methylation(ad.AnnData(X=np.zeros((1, N))), meth)
    with pytest.raises(ValueError, match="nope"):
        epi.tl.motif_methylation(_atac(), meth, cluster_key="nope")
    far = _meth()[0]
    far.var_names = [f"chr9:{i * 10}-{i * 10 + 5}" for i in range(far.n_vars)]
    with pytest.raises(ValueError, match="no overlap"):
        epi.tl.motif_methylation(_atac(), far)
