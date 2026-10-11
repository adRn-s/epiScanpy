"""Per-population multimodal feature matrix."""
from typing import Optional, Dict, List
import warnings
import numpy as np
import pandas as pd
import anndata as ad


def population_matrix(
    mdata: "mudata.MuData",
    pop_map: pd.DataFrame,
    rna_key: str = "rna",
    atac_key: str = "atac",
    meth_key: str = "meth",
    rna_features: Optional[List[str]] = None,
    atac_features: Optional[List[str]] = None,
    meth_features: Optional[List[str]] = None,
    aggregate: str = "mean",  # 'mean' or 'sum'
) -> pd.DataFrame:
    """
    Build a population × modality feature matrix from a MuData and a population map.

    Parameters
    ----------
    mdata : MuData with modalities rna_key, atac_key, meth_key.
    pop_map : DataFrame from match_populations (columns rna_cluster, atac_cluster, meth_cluster, matched).
    rna_key / atac_key / meth_key : modality keys in mdata.mod.
    rna_features : list of gene names to include (default: all).
    atac_features : list of peak names to include (default: all).
    meth_features : list of region names to include (default: all).
    aggregate : 'mean' or 'sum' across cells in a population.

    Returns
    -------
    DataFrame indexed by population (rows = matched population tuples), columns:
    - MultiIndex: (modality, feature_name)
    - Values: aggregated expression/accessibility/methylation per population per feature.
    Only rows where pop_map['matched'] == True are included.
    """
    matched = pop_map[pop_map['matched']].copy()
    if len(matched) == 0:
        return pd.DataFrame()

    def _get_modality(mdata, key, prefix):
        if key not in mdata.mod:
            return None, []
        mod = mdata[key]
        # strip prefix from obs_names if present
        obs_names = mod.obs_names.astype(str)
        if obs_names.str.startswith(prefix + ':').any():
            obs_names = obs_names.str.replace(f'^{prefix}:', '', regex=True)
        mod.obs_names = obs_names
        return mod, mod.var_names.astype(str).tolist()

    rna_mod, rna_vars = _get_modality(mdata, rna_key, 'rna')
    atac_mod, atac_vars = _get_modality(mdata, atac_key, 'atac')
    meth_mod, meth_vars = _get_modality(mdata, meth_key, 'met')

    results = []
    for _, row in matched.iterrows():
        pop_label = f"{row['rna_cluster']}|{row['atac_cluster']}"
        if row['meth_cluster'] is not None:
            pop_label += f"|{row['meth_cluster']}"
        row_data = {}
        # RNA
        if rna_mod is not None and row['rna_cluster'] in rna_mod.obs_names:
            cells = rna_mod.obs_names == row['rna_cluster']
            if cells.any():
                X = rna_mod.X[cells].toarray() if hasattr(rna_mod.X, 'toarray') else rna_mod.X[cells]
                if aggregate == 'mean':
                    vals = X.mean(axis=0)
                else:
                    vals = X.sum(axis=0)
                for vi, v in enumerate(rna_vars):
                    if rna_features is None or v in rna_features:
                        row_data[('rna', v)] = vals[vi]
        # ATAC
        if atac_mod is not None and row['atac_cluster'] in atac_mod.obs_names:
            cells = atac_mod.obs_names == row['atac_cluster']
            if cells.any():
                X = atac_mod.X[cells].toarray() if hasattr(atac_mod.X, 'toarray') else atac_mod.X[cells]
                if aggregate == 'mean':
                    vals = X.mean(axis=0)
                else:
                    vals = X.sum(axis=0)
                for vi, v in enumerate(atac_vars):
                    if atac_features is None or v in atac_features:
                        row_data[('atac', v)] = vals[vi]
        # Methylation
        if meth_mod is not None and row['meth_cluster'] is not None and row['meth_cluster'] in meth_mod.obs_names:
            cells = meth_mod.obs_names == row['meth_cluster']
            if cells.any():
                X = meth_mod.X[cells].toarray() if hasattr(meth_mod.X, 'toarray') else meth_mod.X[cells]
                if aggregate == 'mean':
                    vals = X.mean(axis=0)
                else:
                    vals = X.sum(axis=0)
                for vi, v in enumerate(meth_vars):
                    if meth_features is None or v in meth_features:
                        row_data[('meth', v)] = vals[vi]
        results.append((pop_label, row_data))

    if not results:
        return pd.DataFrame()
    df = pd.DataFrame([r[1] for r in results], index=[r[0] for r in results])
    df.columns = pd.MultiIndex.from_tuples(df.columns, names=['modality', 'feature'])
    return df
