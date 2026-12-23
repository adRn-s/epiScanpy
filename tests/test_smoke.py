import anndata as ad
import numpy as np
import pandas as pd
import pytest

import episcanpy as epi


def _adata(n_vars, names, offset=0.0):
    return ad.AnnData(
        np.arange(3 * n_vars, dtype=float).reshape(3, n_vars) + offset,
        obs=pd.DataFrame(index=["c1", "c2", "c3"]),
        var=pd.DataFrame(index=names),
    )


@pytest.mark.parametrize("reader", [epi.read, epi.read_h5ad])
def test_read_h5ad_roundtrip(tmp_path, reader):
    a = _adata(4, list("abcd"))
    f = tmp_path / "x.h5ad"
    a.write(f)
    b = reader(f)
    np.testing.assert_array_equal(b.X, a.X)
    assert list(b.obs_names) == list(a.obs_names)
    assert list(b.var_names) == list(a.var_names)


def test_methylation_build_and_load(tmp_path):
    (tmp_path / "cell1.txt").write_text(
        "1\t150\t+\tCGG\t3\t4\t1\n"
        "1\t160\t+\tCHH\t2\t2\t1\n"
        "1\t350\t+\tCGG\t0\t2\t0\n"
    )
    (tmp_path / "cell2.txt").write_text(
        "1\t150\t+\tCGG\t1\t1\t1\n"
        "1\t550\t+\tCGG\t2\t2\t1\n"
    )
    features = {"1": [[100, 200], [300, 400], [500, 600]]}
    out = tmp_path / "mtx.tsv"
    epi.ct.build_count_mtx(
        ["cell1.txt", "cell2.txt"], features,
        path=str(tmp_path) + "/", output_file=str(out),
        writing_option="w", meth_context="CG", verbosity=False,
    )
    a = epi.ct.load_met_noimput("mtx.tsv", path=str(tmp_path) + "/")
    assert list(a.obs_names) == ["cell1.txt", "cell2.txt"]
    assert a.shape == (2, 3)
    np.testing.assert_allclose(
        np.asarray(a.X, dtype=float),
        [[0.6, 0.0, np.nan], [0.5, np.nan, 2 / 3]],
        atol=1e-3, equal_nan=True,
    )
    assert a.uns["omic"] == "methylation"


def test_methylation_bin_with_multiple_cytosines(tmp_path):
    # 2nd+ cytosine in a bin must contribute its own counts, not the 1st's
    (tmp_path / "cell1.txt").write_text(
        "1\t120\t+\tCGG\t1\t2\t1\n"
        "1\t130\t+\tCGG\t3\t4\t1\n"
    )
    (tmp_path / "cell2.txt").write_text("1\t120\t+\tCGG\t1\t1\t1\n")
    out = tmp_path / "mtx.tsv"
    epi.ct.build_count_mtx(
        ["cell1.txt", "cell2.txt"], {"1": [[100, 200]]},
        path=str(tmp_path) + "/", output_file=str(out),
        writing_option="w", meth_context="CG", verbosity=False,
    )
    a = epi.ct.load_met_noimput("mtx.tsv", path=str(tmp_path) + "/")
    assert a.shape == (2, 1)
    np.testing.assert_allclose(np.asarray(a.X, dtype=float), [[4 / 7], [0.5]], atol=1e-3)


def test_multidata_roundtrip(tmp_path):
    atac = _adata(4, list("abcd"))
    met = _adata(2, ["w1", "w2"], offset=100)
    epi.MultiData(anndata=[atac, met], omic_key=["atac", "met"]).write(str(tmp_path / "md"))
    back = epi.read_multidata(str(tmp_path / "md"))
    assert back.omic_label == ["atac", "met"]
    for key, orig in (("atac", atac), ("met", met)):
        np.testing.assert_array_equal(back.omic[key].X, orig.X)
        assert list(back.omic[key].obs_names) == list(orig.obs_names)
