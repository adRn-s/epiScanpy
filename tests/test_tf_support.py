import warnings
from types import SimpleNamespace

import numpy as np
import pandas as pd
import anndata as ad
import pytest
import scanpy as sc

import episcanpy as epi

N_PEAKS = 20
PEAKS = [f"chr1:{i * 1000}-{i * 1000 + 500}" for i in range(N_PEAKS)]
REGIONS = [f"chr1:{i * 1000 + 100}-{i * 1000 + 200}" for i in range(10)]  # overlap peaks 0-9
# TF1 hits peaks 0-4 (DA in c1), TF2 hits 10-14 (never DA), TF3 hits 5-9 (DA in c2)
HITS = {0: range(0, 5), 1: range(10, 15), 2: range(5, 10)}
LABELS = np.repeat(["c1", "c2"], 10)


def _atac():
    rng = np.random.default_rng(0)
    X = rng.random((20, N_PEAKS))
    X[:10, 0:5] += 5
    X[10:, 5:10] += 5
    a = ad.AnnData(X=X.astype(np.float32))
    a.var_names = PEAKS
    a.obs_names = [f"a{i}" for i in range(20)]
    a.obs["leiden"] = pd.Categorical(LABELS)
    # real DA test + real motif_enrichment; only the motif-hit table is hand-built
    sc.tl.rank_genes_groups(a, "leiden", method="t-test", n_genes=5, key_added="rank_features_groups")
    a.uns["motif_search"] = {
        "tf_motifs": [SimpleNamespace(name=f"TF{i + 1}", base_id=f"MA000{i}") for i in range(3)],
        "results": [{"motif_idx": m, "feature_idx": p} for m, ps in HITS.items() for p in ps],
    }
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        epi.tl.motif_enrichment(a)
    return a


def _rna():
    X = np.zeros((20, 3), np.float32)
    X[:10, 0] = 2  # TF1 only in c1
    X[:, 1] = 1  # TF2 everywhere
    X[10:, 2] = 3  # TF3 only in c2
    r = ad.AnnData(X=X)
    r.var_names = ["TF1", "TF2", "TF3"]
    r.obs_names = [f"r{i}" for i in range(20)]
    r.obs["leiden"] = pd.Categorical(LABELS)
    return r


def _meth():
    X = np.zeros((20, 10), np.float32)
    X[:10, :5] = 0.1  # c1: peaks 0-4 hypomethylated
    X[:10, 5:] = 0.9
    X[10:, :5] = 0.9
    X[10:, 5:] = 0.1  # c2: peaks 5-9 hypomethylated
    m = ad.AnnData(X=X)
    m.var_names = REGIONS
    m.obs_names = [f"m{i}" for i in range(20)]
    m.obs["leiden"] = pd.Categorical(LABELS)
    return m


def _table(**kw):
    df = epi.tl.tf_support(_atac(), ["TF1", "TF2", "TF3"], **kw)
    return df.set_index(["tf", "cluster"])


def test_three_layers_scored_per_tf_and_cluster():
    t = _table(rna_adata=_rna(), meth_adata=_meth())
    assert len(t) == 6
    cols = ["motif_enriched", "tf_expressed", "targets_hypomethylated", "support"]
    assert t.loc[("TF1", "c1"), cols].tolist() == [True, True, True, 3]
    assert t.loc[("TF1", "c2"), cols].tolist() == [False, False, False, 0]
    assert t.loc[("TF3", "c2"), cols].tolist() == [True, True, True, 3]
    assert t.loc[("TF3", "c1"), cols].tolist() == [False, False, False, 0]
    # TF2: expressed everywhere, motif never enriched, hits overlap no methylation region
    assert t.loc[("TF2", "c1"), cols].tolist() == [False, True, False, 1]
    assert t.loc[("TF2", "c2"), cols].tolist() == [False, True, False, 1]


def test_missing_modalities_score_false():
    t = _table()
    assert not t["tf_expressed"].any() and not t["targets_hypomethylated"].any()
    assert t.loc[("TF1", "c1"), "support"] == 1


def test_cluster_filter():
    df = epi.tl.tf_support(_atac(), ["TF1"], rna_adata=_rna(), cluster="c2")
    assert df["cluster"].tolist() == ["c2"]


def test_errors():
    a = _atac()
    with pytest.raises(ValueError, match="TF9"):
        epi.tl.tf_support(a, ["TF9"])
    with pytest.raises(ValueError, match="c9"):
        epi.tl.tf_support(a, ["TF1"], cluster="c9")
    a.uns.pop("motif_enrichment")
    with pytest.raises(ValueError, match="motif_enrichment"):
        epi.tl.tf_support(a, ["TF1"])


def test_tf_name_match_is_case_insensitive():
    # JASPAR spells SPI1 as "Spi1"; user/RNA symbols differ in case
    a = _atac()
    a.uns["motif_search"]["tf_motifs"][0].name = "Tf1"
    a.uns["motif_enrichment"]["results"]["c1"]["tf_name"] = a.uns["motif_enrichment"]["results"]["c1"]["tf_name"].replace("TF1", "Tf1")
    rna = _rna()
    rna.var_names = ["TF1", "TF2", "TF3"]
    row = epi.tl.tf_support(a, ["TF1"], rna_adata=rna, cluster="c1").iloc[0]
    assert row["motif_enriched"] and row["tf_expressed"]
