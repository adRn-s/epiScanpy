import numpy as np
import pandas as pd
import pytest
import anndata as ad

import episcanpy.tools._motif_search as _ms
import episcanpy.tools._enrichment_analysis as _ea
import episcanpy.tools._tf_support as _tfs

from episcanpy.tools._tf_support import tf_support
from collections import namedtuple

# mimic the motif object attributes used by the pipeline
Motif = namedtuple("Motif", ["name", "base_id"])


@pytest.fixture(autouse=True)
def _no_network(monkeypatch):
    # tf_support calls real search_motifs/motif_enrichment; stub them so no
    # JASPAR download happens. They respect pre-set uns.
    def fake_search(adata, tf_names, release="JASPAR2022", **kw):
        return adata
    def fake_enrich(adata, alpha=0.05, **kw):
        return adata
    monkeypatch.setattr(_ms, "search_motifs", fake_search)
    monkeypatch.setattr(_ea, "motif_enrichment", fake_enrich)
    # _tf_support imports episcanpy lazily; patch the resolved attribute too
    import episcanpy as epi
    monkeypatch.setattr(epi.tl, "search_motifs", fake_search)
    monkeypatch.setattr(epi.tl, "motif_enrichment", fake_enrich)
import pytest
import anndata as ad

from episcanpy.tools._tf_support import tf_support
from collections import namedtuple

# mimic the motif object attributes used by the pipeline
Motif = namedtuple("Motif", ["name", "base_id"])


def _make_atac():
    n_cells, n_peaks = 30, 5
    rng = np.random.default_rng(0)
    X = rng.integers(0, 10, size=(n_cells, n_peaks)).astype(np.float32)
    obs = pd.DataFrame(
        {"leiden": pd.Categorical(["c0"] * 10 + ["c1"] * 10 + ["c2"] * 10)}
    )
    var = pd.DataFrame(index=[f"chr1:{i*100}-{i*100+50}" for i in range(n_peaks)])
    a = ad.AnnData(X=X, obs=obs, var=var)
    # pre-computed motif search results (mock genome search)
    a.var["seq"] = ["ACGTTTAA", "GGCCTTAA", "TTACGGCC", "ATGCATGC", "ATGCATGC"]
    tf_motifs = [Motif("TCF7", 0), Motif("LEF1", 1), Motif("FOXP3", 2)]
    search_res = []
    # TCF7 (idx 0) hits peaks 0,1 ; LEF1 (idx 1) hits peak 2 ; FOXP3 (idx 2) hits peaks 3,4
    for fi in (0, 1):
        search_res.append({"motif_idx": 0, "feature_idx": fi})
    search_res.append({"motif_idx": 1, "feature_idx": 2})
    for fi in (3, 4):
        search_res.append({"motif_idx": 2, "feature_idx": fi})
    a.uns["motif_search"] = {"tf_motifs": tf_motifs, "results": search_res}

    # mock motif_enrichment output: per-group DataFrame with tf_name, pval
    enr = {}
    for cl in ["c0", "c1", "c2"]:
        enr[cl] = pd.DataFrame(
            {
                "tf_name": ["TCF7", "LEF1", "FOXP3"],
                "pval": [0.01, 0.5, 0.2],
            }
        )
    a.uns["motif_enrichment"] = {"results": enr}
    return a


def _make_rna(expressed_tfs=("TCF7", "LEF1", "FOXP3")):
    n_cells = 30
    tf_names = ["TCF7", "LEF1", "FOXP3"]
    X = np.zeros((n_cells, len(tf_names)), dtype=np.float32)
    for j, tf in enumerate(tf_names):
        if tf in expressed_tfs:
            X[:, j] = 1.0
    obs = pd.DataFrame(
        {"leiden": pd.Categorical(["c0"] * 10 + ["c1"] * 10 + ["c2"] * 10)}
    )
    var = pd.DataFrame(index=tf_names)
    return ad.AnnData(X=X, obs=obs, var=var)


def _make_meth(hypo=(True, True)):
    n_cells, n_regions = 10, 2
    X = np.zeros((n_cells, n_regions), dtype=np.float32)
    for j, h in enumerate(hypo):
        X[:, j] = 0.1 if h else 0.9
    var = pd.DataFrame(index=["chr1:0-150", "chr1:250-450"])
    return ad.AnnData(X=X, var=var)


def test_row_count_and_support_range():
    atac = _make_atac()
    df = tf_support(atac, ["TCF7", "LEF1", "FOXP3"], genome=None)
    assert len(df) == 3 * 3  # 3 TFs x 3 clusters
    assert df["support"].between(0, 3).all()


def test_all_three_layers_true_support_3():
    atac = _make_atac()
    rna = _make_rna()
    meth = _make_meth(hypo=(True, True))
    df = tf_support(atac, ["TCF7", "LEF1", "FOXP3"], genome=None, rna_adata=rna, meth_adata=meth)
    # TCF7: enriched (pval 0.01), expressed, peaks 0-1 overlap chr1:0-150 (hypometh) -> 3
    tcf7 = df[df["tf"] == "TCF7"]
    assert (tcf7["support"] == 3).all()
    assert tcf7["motif_enriched"].all()
    assert tcf7["tf_expressed"].all()
    assert tcf7["targets_hypomethylated"].all()


def test_missing_rna_meth_reduces_support():
    atac = _make_atac()
    df = tf_support(atac, ["TCF7", "LEF1", "FOXP3"], genome=None)
    # TCF7: enriched only -> support 1
    tcf7 = df[df["tf"] == "TCF7"]
    assert (tcf7["support"] == 1).all()
    assert (tcf7["motif_enriched"] == True).all()
    assert (tcf7["tf_expressed"] == False).all()
    assert (tcf7["targets_hypomethylated"] == False).all()

    # with RNA only -> support 2
    rna = _make_rna()
    df2 = tf_support(atac, ["TCF7", "LEF1", "FOXP3"], genome=None, rna_adata=rna)
    tcf72 = df2[df2["tf"] == "TCF7"]
    assert (tcf72["support"] == 2).all()
    assert (tcf72["tf_expressed"] == True).all()
    assert (tcf72["targets_hypomethylated"] == False).all()


def test_cluster_filter():
    atac = _make_atac()
    df = tf_support(atac, ["TCF7", "LEF1", "FOXP3"], genome=None, cluster="c1")
    assert len(df) == 3
    assert (df["cluster"] == "c1").all()
