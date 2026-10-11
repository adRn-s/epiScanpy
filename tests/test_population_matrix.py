import pytest
import pandas as pd
import numpy as np
import anndata as ad
import mudata
from episcanpy.tools._population_matrix import population_matrix

def test_population_matrix():
    # Setup - mocked data
    rna = ad.AnnData(np.array([[1.0, 2.0], [3.0, 4.0], [5.0, 6.0]]), obs=pd.DataFrame(index=['c1', 'c2', 'c3']), var=pd.DataFrame(index=['g1', 'g2']))
    atac = ad.AnnData(np.array([[0.1, 0.2], [0.3, 0.4], [0.5, 0.6]]), obs=pd.DataFrame(index=['c1', 'c2', 'c3']), var=pd.DataFrame(index=['p1', 'p2']))
    meth = ad.AnnData(np.array([[10.0, 20.0], [30.0, 40.0], [50.0, 60.0]]), obs=pd.DataFrame(index=['c1', 'c2', 'c3']), var=pd.DataFrame(index=['r1', 'r2']))
    
    # Create MuData
    mdata = mudata.MuData({'rna': rna, 'atac': atac, 'meth': meth})
    
    # Set prefixes
    mdata['rna'].obs_names = ['rna:c1', 'rna:c2', 'rna:c3']
    mdata['atac'].obs_names = ['atac:c1', 'atac:c2', 'atac:c3']
    mdata['meth'].obs_names = ['met:c1', 'met:c2', 'met:c3']
    
    # Hand-crafted pop_map
    pop_map = pd.DataFrame({
        'rna_cluster': ['c1', 'c2'],
        'atac_cluster': ['c1', 'c2'],
        'meth_cluster': ['c1', 'c2'],
        'matched': [True, True]
    })
    
    # Execute
    result = population_matrix(mdata, pop_map, rna_key='rna', atac_key='atac', meth_key='meth', aggregate='mean')
    
    # Assertions
    assert result.shape == (2, 6)  # 2 populations, 3 modalities * 2 features = 6 columns
    assert 'rna' in result.columns.get_level_values('modality')
    assert 'atac' in result.columns.get_level_values('modality')
    assert 'meth' in result.columns.get_level_values('modality')
    
    # Check values
    assert result.loc['c1|c1|c1', ('rna', 'g1')] == 1.0
    
    # Test empty if no matched
    pop_map_empty = pd.DataFrame({
        'rna_cluster': ['c1'],
        'atac_cluster': ['c1'],
        'meth_cluster': ['c1'],
        'matched': [False]
    })
    result_empty = population_matrix(mdata, pop_map_empty)
    assert result_empty.empty
