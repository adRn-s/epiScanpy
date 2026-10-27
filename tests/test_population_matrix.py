import numpy as np
import pandas as pd
import anndata as ad
import mudata
import pytest

import episcanpy as epi

FEATS = ["g1", "g2", "g3"]


def _mod(prefix, labels, seed):
    rng = np.random.default_rng(seed)
    a = ad.AnnData(X=rng.random((len(labels), 3)).astype(np.float32))
    a.var_names = FEATS
    a.obs_names = [f"{prefix}{i}" for i in range(len(labels))]
    a.obs["leiden"] = pd.Categorical(labels)
    return a


def _mdata():
    mods = {
        "rna": _mod("r", list("AABBCC"), 0),
        "atac": _mod("a", list("XXYYZZ"), 1),
        "meth": _mod("m", list("PPQQRR"), 2),
    }
    return mods, mudata.MuData(mods)


POP = pd.DataFrame(
    {
        "rna_cluster": ["A", "B", "C"],
        "atac_cluster": ["X", "Y", "Z"],
        "meth_cluster": ["P", "Q", "R"],
        "matched": [True, True, False],
    }
)


def _mean(a, cluster):
    return np.asarray(a.X)[(a.obs["leiden"] == cluster).to_numpy()].mean(0)


def test_values_are_cluster_means_for_matched_rows_only():
    mods, md = _mdata()
    out = epi.tl.population_matrix(md, POP)
    assert list(out.index) == ["A|X|P", "B|Y|Q"]
    assert list(out.columns) == [(m, f) for m in ("rna", "atac", "meth") for f in FEATS]
    assert out.columns.names == ["modality", "feature"]
    for label, (r, a, m) in {"A|X|P": "AXP", "B|Y|Q": "BYQ"}.items():
        for mod, cl in (("rna", r), ("atac", a), ("meth", m)):
            np.testing.assert_allclose(out.loc[label, mod].to_numpy(), _mean(mods[mod], cl), rtol=1e-6)


def test_sum_aggregate_and_feature_subset():
    mods, md = _mdata()
    out = epi.tl.population_matrix(md, POP, aggregate="sum", features=["g2"])
    expected = np.asarray(mods["rna"].X)[:2, 1].sum()
    np.testing.assert_allclose(out.loc["A|X|P", ("rna", "g2")], expected, rtol=1e-6)
    assert out.shape == (2, 3)


def test_without_methylation_modality():
    mods, _ = _mdata()
    md = mudata.MuData({k: mods[k] for k in ("rna", "atac")})
    out = epi.tl.population_matrix(md, POP.assign(meth_cluster=None))
    assert set(out.columns.get_level_values("modality")) == {"rna", "atac"}


def test_no_matched_rows_gives_empty():
    _, md = _mdata()
    assert epi.tl.population_matrix(md, POP.assign(matched=False)).empty


def test_errors():
    mods, md = _mdata()
    with pytest.raises(ValueError, match="not found"):
        epi.tl.population_matrix(md, POP.assign(rna_cluster=["Q", "B", "C"]))
    with pytest.raises(ValueError, match="obs\\['nope'\\]"):
        epi.tl.population_matrix(md, POP, rna_cluster_key="nope")
    with pytest.raises(ValueError, match="shared"):
        epi.tl.population_matrix(md, POP, features=["g1", "zzz"])
    with pytest.raises(ValueError, match="aggregate"):
        epi.tl.population_matrix(md, POP, aggregate="median")
    mods["atac"].var_names = ["p1", "p2", "p3"]
    with pytest.raises(ValueError, match="shared"):
        epi.tl.population_matrix(mudata.MuData(mods), POP)
