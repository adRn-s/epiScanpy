"""Tests for regulatory_elements classification."""
import numpy as np
import pandas as pd
import pytest

from episcanpy.tools._regulatory import regulatory_elements


def test_regulatory_basic():
    """Test basic classification with 3 populations, 3 genes."""
    # Create pop_matrix: rows=populations, cols=MultiIndex (modality, feature)
    # pop1: rna=high, atac=high, meth=low → 'active'
    # pop2: rna=low, atac=low, meth=high → 'repressed'
    # pop3: mixed → 'ambiguous'

    # Build MultiIndex columns with proper names
    cols = pd.MultiIndex.from_tuples([
        ('rna', 'GeneA'), ('rna', 'GeneB'), ('rna', 'GeneC'),
        ('atac', 'GeneA'), ('atac', 'GeneB'), ('atac', 'GeneC'),
        ('meth', 'GeneA'), ('meth', 'GeneB'), ('meth', 'GeneC')
    ], names=['modality', 'feature'])

    # GeneC: make pop1 values higher so z-scores exceed threshold
    data = {
        ('rna', 'GeneA'): [10, 1, 5],
        ('rna', 'GeneB'): [8, 2, 4],
        ('rna', 'GeneC'): [20, 3, 7],  # higher RNA in pop1
        ('atac', 'GeneA'): [9, 1, 5],
        ('atac', 'GeneB'): [7, 2, 4],
        ('atac', 'GeneC'): [19, 3, 6],  # higher ATAC in pop1
        ('meth', 'GeneA'): [1, 10, 5],
        ('meth', 'GeneB'): [2, 9, 4],
        ('meth', 'GeneC'): [1, 8, 5],  # lower meth in pop1
    }
    pop_matrix = pd.DataFrame(data, index=['pop1', 'pop2', 'pop3'], columns=cols)

    result = regulatory_elements(pop_matrix, rna_threshold=0.5, atac_threshold=0.5, meth_threshold=0.5)

    # Check shape
    assert result.shape == (3, 3), f"Expected shape (3, 3), got {result.shape}"

    # Check values are in expected set
    valid_vals = {'active', 'repressed', 'ambiguous'}
    assert set(result.values.flatten()).issubset(valid_vals), \
        f"Found unexpected values: {set(result.values.flatten()) - valid_vals}"

    # pop1 should be active for all genes (rna high, atac high, meth low)
    assert result.loc['pop1', 'GeneA'] == 'active'
    assert result.loc['pop1', 'GeneB'] == 'active'
    assert result.loc['pop1', 'GeneC'] == 'active'

    # pop2 should be repressed for all genes (rna low, atac low, meth high)
    assert result.loc['pop2', 'GeneA'] == 'repressed'
    assert result.loc['pop2', 'GeneB'] == 'repressed'
    assert result.loc['pop2', 'GeneC'] == 'repressed'

    # pop3 should be ambiguous (mixed: pop3 has medium values)
    assert result.loc['pop3', 'GeneA'] == 'ambiguous'
    assert result.loc['pop3', 'GeneB'] == 'ambiguous'
    assert result.loc['pop3', 'GeneC'] == 'ambiguous'


def test_regulatory_threshold_flip():
    """Test that changing thresholds flips labels."""
    # Build MultiIndex columns with proper names
    cols = pd.MultiIndex.from_tuples([
        ('rna', 'GeneA'), ('rna', 'GeneB'),
        ('atac', 'GeneA'), ('atac', 'GeneB'),
        ('meth', 'GeneA'), ('meth', 'GeneB')
    ], names=['modality', 'feature'])

    data = {
        ('rna', 'GeneA'): [10, 1, 5],
        ('rna', 'GeneB'): [8, 2, 4],
        ('atac', 'GeneA'): [9, 1, 5],
        ('atac', 'GeneB'): [7, 2, 4],
        ('meth', 'GeneA'): [1, 10, 5],
        ('meth', 'GeneB'): [2, 9, 4],
    }
    pop_matrix = pd.DataFrame(data, index=['pop1', 'pop2', 'pop3'], columns=cols)

    # With default thresholds, pop1=active, pop2=repressed
    result_default = regulatory_elements(pop_matrix, rna_threshold=0.5, atac_threshold=0.5, meth_threshold=0.5)
    assert result_default.loc['pop1', 'GeneA'] == 'active'
    assert result_default.loc['pop2', 'GeneA'] == 'repressed'

    # With very high thresholds, labels should change (likely to ambiguous)
    result_high = regulatory_elements(pop_matrix, rna_threshold=5, atac_threshold=5, meth_threshold=5)
    # With threshold=5, raw values won't produce z-scores exceeding threshold
    # pop1 should not be active, pop2 should not be repressed
    assert result_high.loc['pop1', 'GeneA'] != 'active'
    assert result_high.loc['pop2', 'GeneA'] != 'repressed'


def test_regulatory_empty_input():
    """Test that empty input returns empty output."""
    pop_matrix = pd.DataFrame()
    result = regulatory_elements(pop_matrix)
    assert result.empty
    assert result.shape == (0, 0)


def test_regulatory_all_ambiguous():
    """Test with uniformly mixed values producing all ambiguous."""
    # Build MultiIndex columns with proper names
    cols = pd.MultiIndex.from_tuples([
        ('rna', 'GeneA'), ('rna', 'GeneB'),
        ('atac', 'GeneA'), ('atac', 'GeneB'),
        ('meth', 'GeneA'), ('meth', 'GeneB')
    ], names=['modality', 'feature'])

    data = {
        ('rna', 'GeneA'): [5, 5, 5],
        ('rna', 'GeneB'): [5, 5, 5],
        ('atac', 'GeneA'): [5, 5, 5],
        ('atac', 'GeneB'): [5, 5, 5],
        ('meth', 'GeneA'): [5, 5, 5],
        ('meth', 'GeneB'): [5, 5, 5],
    }
    pop_matrix = pd.DataFrame(data, index=['pop1', 'pop2', 'pop3'], columns=cols)

    result = regulatory_elements(pop_matrix, rna_threshold=0.5, atac_threshold=0.5, meth_threshold=0.5)
    # All z-scores = 0, so all should be ambiguous
    assert all(result.iloc[:, 0] == 'ambiguous')
    assert all(result.iloc[:, 1] == 'ambiguous')
