import warnings

import numpy as np
import pandas as pd
import anndata as ad

import episcanpy as epi
from episcanpy.tools._motif_search import fetch_motifs


def test_search_motifs_finds_planted_consensus_with_bundled_jaspar():
    """Real search_motifs on JASPAR2022 shipped in pyjaspar (no network)."""
    motif = fetch_motifs(["CTCF"])[0]  # MA0139
    site = str(motif.consensus)
    rng = np.random.default_rng(0)

    def rand(n):
        return "".join(rng.choice(list("ACGT"), n))

    seqs = [rand(200) for _ in range(6)]
    planted = {1: 50, 4: 120}
    for i, p in planted.items():
        seqs[i] = seqs[i][:p] + site + seqs[i][p + len(site):]
    a = ad.AnnData(X=np.zeros((2, 6), np.float32))
    a.var_names = [f"chr1:{i * 1000}-{i * 1000 + 200}" for i in range(6)]
    a.var["seq"] = seqs
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        epi.tl.search_motifs(a, ["CTCF"], n_jobs=1)
    names = [m.base_id for m in a.uns["motif_search"]["tf_motifs"]]
    mi = names.index("MA0139")
    hits = pd.DataFrame(a.uns["motif_search"]["results"])
    h = hits[hits["motif_idx"] == mi]
    assert set(planted) <= set(h["feature_idx"])
    for i, p in planted.items():
        row = h[h["feature_idx"] == i]
        assert (row["pos"] == p).any()
        assert row["score"].max() == 1.0  # consensus scores the PSSM maximum
