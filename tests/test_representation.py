import numpy as np
import anndata as ad
import pytest
from sklearn.decomposition import TruncatedSVD

import episcanpy as epi

X = np.arange(24).reshape(6, 4).astype(float)


def _svd(mat):
    return TruncatedSVD(
        n_components=3, algorithm="arpack", n_iter=10, random_state=42
    ).fit_transform(mat)


def test_lsi_representation_counts():
    a = ad.AnnData(X=X)
    epi.pp.lsi(a, n_components=3, representation="X")
    assert a.obsm["X_lsi"].shape == (6, 3)
    x = a.obsm["X_lsi"].copy()
    epi.pp.lsi(a, n_components=3, representation="counts")
    np.testing.assert_array_equal(x, a.obsm["X_lsi"])


def test_lsi_default_rep_is_tfidf():
    a = ad.AnnData(X=X)
    epi.pp.lsi(a, n_components=3)
    assert "tf-idf" in a.layers
    # default path == explicit pipeline: tfidf layer -> SVD on that layer
    b = ad.AnnData(X=X)
    epi.pp.tfidf(b, norm="l1")
    np.testing.assert_array_equal(a.obsm["X_lsi"], _svd(b.layers["tf-idf"]))


def test_lsi_representation_layer():
    a = ad.AnnData(X=X)
    a.layers["mylayer"] = a.X.copy()
    epi.pp.lsi(a, n_components=3, representation="mylayer")
    np.testing.assert_array_equal(a.obsm["X_lsi"], _svd(a.layers["mylayer"]))


def test_lsi_unknown_representation_raises():
    a = ad.AnnData(X=X)
    with pytest.raises(ValueError, match="nope"):
        epi.pp.lsi(a, n_components=3, representation="nope")


def test_lsi_legacy_tf_idf_layer_alias():
    a = ad.AnnData(X=X)
    epi.pp.lsi(a, n_components=3, tf_idf_layer="tf-idf")
    assert "tf-idf" in a.layers
    assert a.obsm["X_lsi"].shape == (6, 3)
