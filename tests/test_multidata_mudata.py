import anndata as ad
import numpy as np
import pandas as pd
import pytest

import episcanpy as epi


def _adata(obs, var, offset=0.0):
    return ad.AnnData(
        np.arange(len(obs) * len(var), dtype=float).reshape(len(obs), len(var)) + offset,
        obs=pd.DataFrame(index=obs),
        var=pd.DataFrame(index=var),
    )


def test_to_mudata_prefixes_only_unpaired_modalities():
    # same barcodes in both modalities, but "met" is a different set of cells
    atac = _adata(["c1", "c2", "c3"], ["p1", "p2"])
    met = _adata(["c1", "c2", "c3"], ["w1", "w2"], offset=100)
    with pytest.warns(FutureWarning):
        md = epi.MultiData(anndata=[atac, met], omic_key=["atac", "met"], paired=[True, False])

    mdata = md.to_mudata()

    assert list(mdata["atac"].obs_names) == ["c1", "c2", "c3"]
    assert list(mdata["met"].obs_names) == ["met:c1", "met:c2", "met:c3"]
    # identical barcodes must not collapse into 3 cells
    assert mdata.n_obs == 6
    assert mdata.uns["paired"] == {"atac": True, "met": False}
    # inputs untouched
    assert list(met.obs_names) == ["c1", "c2", "c3"]
    np.testing.assert_array_equal(mdata["met"].X, met.X)


def test_to_mudata_paired_modalities_share_cells():
    rna = _adata(["c1", "c2"], ["g1"])
    atac = _adata(["c1", "c2"], ["p1", "p2"])
    with pytest.warns(FutureWarning):
        md = epi.MultiData(anndata=[rna, atac], omic_key=["rna", "atac"])

    mdata = md.to_mudata()

    assert mdata.n_obs == 2
    assert mdata.uns["paired"] == {"rna": True, "atac": True}


def test_read_multidata_roundtrip_to_mudata(tmp_path):
    # keys ending in a/d/h/5 or containing "_" used to be mangled by rstrip('.h5ad')
    def make(obs, var):
        return ad.AnnData(np.ones((len(obs), len(var))),
                          obs=pd.DataFrame(index=obs), var=pd.DataFrame(index=var))

    md = epi.MultiData(anndata=[make(["c1", "c2"], ["g"]), make(["c1", "c2"], ["p"])],
                       omic_key=["rna", "scatac_d"], paired=[True, False])
    folder = str(tmp_path / "md")
    md.write(folder)

    back = epi.read_multidata(folder)
    assert back.omic_label == ["rna", "scatac_d"]
    assert back.paired == [True, False]

    mdata = back.to_mudata()
    assert mdata.uns["paired"] == {"rna": True, "scatac_d": False}
    assert list(mdata["scatac_d"].obs_names) == ["scatac_d:c1", "scatac_d:c2"]
    assert list(mdata["rna"].obs_names) == ["c1", "c2"]
