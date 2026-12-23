import numpy as np
import pandas as pd
import anndata as ad
import pytest

import episcanpy as epi

GENES = [f"g{i}" for i in range(5)]
PEAKS = [f"chr1:{i * 200 + 100}-{i * 200 + 200}" for i in range(5)]
REGIONS = [f"chr1:{i * 200 + 120}-{i * 200 + 180}" for i in range(5)]
# cluster profiles (one value per feature)
HIGH = {"A": [1, 1, 0, 0, 0], "B": [0, 0, 1, 0, 0], "C": [0, 0, 0, 1, 1]}
ATAC_OF = dict(zip("ABC", "XYZ"))
METH_OF = dict(zip("XYZ", "PQR"))


def _adata(labels, prof, names, prefix, seed, invert=False):
    rng = np.random.default_rng(seed)
    X = np.vstack([np.array(prof[lab], float) for lab in labels])
    if invert:
        X = 1 - X
    a = ad.AnnData(X=(X + rng.normal(0, 0.05, X.shape)).astype(np.float32))
    a.var_names = names
    a.obs_names = [f"{prefix}{i}" for i in range(len(labels))]
    a.obs["leiden"] = pd.Categorical(labels)
    return a


def _data():
    rna_l = np.repeat(list("ABC"), 10)
    atac_l = np.repeat(list("XYZ"), 10)
    meth_l = np.repeat(list("PQR"), 10)
    rna = _adata(rna_l, HIGH, GENES, "r", 0)
    atac_prof = {ATAC_OF[k]: v for k, v in HIGH.items()}
    atac = _adata(atac_l, atac_prof, PEAKS, "a", 1)
    ga = _adata(atac_l, atac_prof, GENES, "a", 2)  # gene activity: genes x same cells
    meth_prof = {METH_OF[k]: v for k, v in atac_prof.items()}
    meth = _adata(meth_l, meth_prof, REGIONS, "m", 3, invert=True)  # accessible <-> hypomethylated
    return rna, atac, ga, meth


def test_matches_rna_atac_and_atac_meth_populations():
    rna, atac, ga, meth = _data()
    df = epi.tl.match_populations(rna, atac, meth, gene_activity=ga)
    assert len(df) == 9
    matched = df[df["matched"]]
    assert set(zip(matched["rna_cluster"], matched["atac_cluster"])) == {("A", "X"), ("B", "Y"), ("C", "Z")}
    assert matched.set_index("atac_cluster")["meth_cluster"].to_dict() == METH_OF
    assert (matched["rna_atac_correlation"] > 0.9).all()
    assert (matched["atac_meth_correlation"] < -0.9).all()
    assert (df["atac_meth_n_overlaps"] == 5).all()


def test_without_methylation_has_no_meth_columns_filled():
    rna, atac, ga, _ = _data()
    df = epi.tl.match_populations(rna, atac, gene_activity=ga)
    assert df["meth_cluster"].isna().all() and df["atac_meth_correlation"].isna().all()
    assert df["matched"].sum() == 3


def test_result_independent_of_cell_order():
    rna, atac, ga, meth = _data()
    ref = epi.tl.match_populations(rna, atac, meth, gene_activity=ga)
    perm = np.random.default_rng(7).permutation(atac.n_obs)
    got = epi.tl.match_populations(rna[::-1].copy(), atac[perm].copy(), meth[::-1].copy(), gene_activity=ga[perm].copy())
    pd.testing.assert_frame_equal(ref, got)


def test_requires_gene_activity_aligned_with_atac():
    rna, atac, ga, _ = _data()
    with pytest.raises(ValueError, match="gene_activity"):
        epi.tl.match_populations(rna, atac)
    with pytest.raises(ValueError, match="obs_names"):
        epi.tl.match_populations(rna, atac, gene_activity=ga[::-1].copy())


def test_no_common_genes_raises():
    rna, atac, ga, _ = _data()
    ga.var_names = [f"x{i}" for i in range(5)]
    with pytest.raises(ValueError, match="common genes"):
        epi.tl.match_populations(rna, atac, gene_activity=ga)


def test_too_few_overlaps_raises():
    rna, atac, ga, meth = _data()
    meth = meth[:, :2].copy()
    with pytest.raises(ValueError, match="overlapping"):
        epi.tl.match_populations(rna, atac, meth, gene_activity=ga)
