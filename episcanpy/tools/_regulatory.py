"""Regulatory element classification from multimodal population matrix."""
import numpy as np
import pandas as pd


def regulatory_elements(
    pop_matrix: pd.DataFrame,
    rna_threshold: float = 0.5,
    atac_threshold: float = 0.5,
    meth_threshold: float = 0.5,
) -> pd.DataFrame:
    """
    Classify regulatory elements per population from multimodal signals.

    Parameters
    ----------
    pop_matrix : DataFrame from population_matrix (rows = populations, cols = MultiIndex (modality, feature)).
    rna_threshold : z-score threshold for RNA up/down (feature z-scored across populations).
    atac_threshold : same for ATAC.
    meth_threshold : same for methylation (note: meth DOWN = hypomethylated = active).

    Returns
    -------
    DataFrame indexed by population, columns = features (genes), values = {'active', 'repressed', 'ambiguous'}.
    Classification per population per feature:
    - 'active':   RNA z > rna_threshold AND ATAC z > atac_threshold AND meth z < -meth_threshold
    - 'repressed': RNA z < -rna_threshold AND ATAC z < -atac_threshold AND meth z > meth_threshold
    - 'ambiguous': otherwise
    """
    if pop_matrix.empty:
        return pd.DataFrame()

    # z-score each modality's features across populations
    out = pd.DataFrame(index=pop_matrix.index, dtype=object)
    modalities = pop_matrix.columns.get_level_values('modality').unique()
    features = pop_matrix.columns.get_level_values('feature').unique()

    for feat in features:
        row_vals = {}
        for mod in ['rna', 'atac', 'meth']:
            if (mod, feat) in pop_matrix.columns:
                vals = pop_matrix[(mod, feat)].values.astype(float)
                if vals.std() > 0:
                    row_vals[mod] = (vals - vals.mean()) / vals.std()
                else:
                    row_vals[mod] = np.zeros_like(vals)
            else:
                row_vals[mod] = np.full(len(pop_matrix), np.nan)

        for i, pop in enumerate(pop_matrix.index):
            rna_z = row_vals['rna'][i] if 'rna' in row_vals else np.nan
            atac_z = row_vals['atac'][i] if 'atac' in row_vals else np.nan
            meth_z = row_vals['meth'][i] if 'meth' in row_vals else np.nan

            is_active = (rna_z > rna_threshold) and (atac_z > atac_threshold) and (meth_z < -meth_threshold)
            is_repressed = (rna_z < -rna_threshold) and (atac_z < -atac_threshold) and (meth_z > meth_threshold)

            if is_active:
                out.loc[pop, feat] = 'active'
            elif is_repressed:
                out.loc[pop, feat] = 'repressed'
            else:
                out.loc[pop, feat] = 'ambiguous'
    return out