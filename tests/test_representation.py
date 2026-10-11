import pytest
import numpy as np
import anndata as ad
from episcanpy.preprocessing import lsi
from sklearn.decomposition import TruncatedSVD

def test_lsi_representation():
    X = np.arange(24).reshape(6, 4).astype(float)
    a = ad.AnnData(X=X)
    
    # Test representation='X' (and 'counts')
    lsi(a, n_components=3, representation='X')
    x_lsi_x = a.obsm['X_lsi'].copy()
    assert x_lsi_x.shape == (6, 3)
    
    lsi(a, n_components=3, representation='counts')
    x_lsi_counts = a.obsm['X_lsi']
    np.testing.assert_array_equal(x_lsi_x, x_lsi_counts)
    
    # Test default representation='tf-idf' and auto-computation
    a = ad.AnnData(X=X)
    lsi(a, n_components=3)
    assert 'tf-idf' in a.layers
    x_lsi_tfidf = a.obsm['X_lsi'].copy()
    assert x_lsi_tfidf.shape == (6, 3)
    
    # Test representation='mylayer'
    a.layers['mylayer'] = a.X.copy()
    lsi(a, n_components=3, representation='mylayer')
    x_lsi_layer = a.obsm['X_lsi'].copy()
    
    svd = TruncatedSVD(n_components=3, algorithm='arpack', n_iter=10, random_state=42)
    expected = svd.fit_transform(a.layers['mylayer'])
    np.testing.assert_array_equal(x_lsi_layer, expected)
    
    # Test ValueError
    with pytest.raises(ValueError):
        lsi(a, n_components=3, representation='nope')
        
    # Test legacy tf_idf_layer
    a = ad.AnnData(X=X)
    lsi(a, n_components=3, tf_idf_layer='tf-idf')
    assert 'tf-idf' in a.layers
    x_lsi_legacy = a.obsm['X_lsi'].copy()
    
    a_def = ad.AnnData(X=X)
    lsi(a_def, n_components=3)
    np.testing.assert_array_equal(x_lsi_legacy, a_def.obsm['X_lsi'])
    
    # Determinism
    lsi(a, n_components=3, representation='X')
    first = a.obsm['X_lsi'].copy()
    lsi(a, n_components=3, representation='X')
    second = a.obsm['X_lsi'].copy()
    np.testing.assert_array_equal(first, second)
