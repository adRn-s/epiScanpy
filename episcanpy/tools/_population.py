"""Population-level multimodal matching."""
from typing import Optional
import warnings
import numpy as np
import pandas as pd
import anndata as ad
from scipy.sparse import csr_matrix

from .._regions import RegionSet


def match_populations(
    rna_adata: ad.AnnData,
    atac_adata: ad.AnnData,
    meth_adata: Optional[ad.AnnData] = None,
    rna_cluster_key: str = "leiden",
    atac_cluster_key: str = "leiden",
    meth_cluster_key: str = "leiden",
    gtf_file: Optional[str] = None,
    gene_activity_layer: str = "geneactivity",
    upstream: int = 5000,
    annotation: str = "HAVANA",
    min_correlation: float = 0.3,
) -> pd.DataFrame:
    """
    Match cell populations across RNA, ATAC, and optional methylation modalities.
    RNA and ATAC are linked via gene activity (ATAC peaks → gene scores).
    ATAC and methylation are linked via genomic coordinate overlap (peaks ↔ CpG regions).

    Parameters
    ----------
    rna_adata : AnnData with `obs[rna_cluster_key]` cluster labels.
    atac_adata : AnnData with `obs[atac_cluster_key]` cluster labels and peak var_names.
    meth_adata : Optional AnnData with `obs[meth_cluster_key]` and methylation region var_names.
    rna_cluster_key / atac_cluster_key / meth_cluster_key : obs column with cluster labels.
    gtf_file : GTF path for geneactivity. If None, requires `gene_activity_layer` precomputed in atac_adata.
    gene_activity_layer : layer in atac_adata where geneactivity wrote its output (default 'geneactivity').
    upstream : passed to geneactivity if gtf_file given.
    annotation : passed to geneactivity if gtf_file given.
    min_correlation : minimum Pearson correlation to accept a RNA↔ATAC cluster link.

    Returns
    -------
    DataFrame with columns:
    - 'rna_cluster', 'atac_cluster' (always present)
    - 'meth_cluster' (if meth_adata given)
    - 'rna_atac_correlation' (Pearson r of mean gene activity vs mean RNA expr per matched pair)
    - 'atac_meth_n_overlaps' (number of peak↔CpG region overlaps per ATAC↔meth pair, if meth_adata given)
    - 'matched' (bool): whether the pair passes `min_correlation` (and n_overlaps > 0 if meth).
    """
    # 1. RNA cluster centroids (mean expression per gene)
    if rna_cluster_key not in rna_adata.obs:
        raise ValueError(f"rna_adata.obs['{rna_cluster_key}'] not found")
    rna_clusters = rna_adata.obs[rna_cluster_key].astype(str).values
    rna_genes = rna_adata.var_names.astype(str).values
    rna_expr = rna_adata.X.toarray() if hasattr(rna_adata.X, 'toarray') else rna_adata.X
    rna_centroids = pd.DataFrame(rna_expr, index=rna_clusters, columns=rna_genes).groupby(level=0).mean()

    # 2. ATAC gene activity (compute if needed)
    if gene_activity_layer not in atac_adata.layers and gtf_file is None:
        raise ValueError(
            f"gene_activity_layer '{gene_activity_layer}' not in atac_adata.layers and no gtf_file provided"
        )
    if gtf_file is not None:
        with warnings.catch_warnings():
            warnings.simplefilter('ignore')
            ga_adata = __import__('episcanpy', fromlist=['tl']).tl.geneactivity(
                atac_adata, gtf_file=gtf_file, key_added='gene',
                upstream=upstream, annotation=annotation, copy=True
            )
        ga_matrix = ga_adata.X.toarray() if hasattr(ga_adata.X, 'toarray') else ga_adata.X
        ga_genes = ga_adata.var_names.astype(str).values
    else:
        ga_matrix = atac_adata.layers[gene_activity_layer].toarray() \
            if hasattr(atac_adata.layers[gene_activity_layer], 'toarray') \
            else atac_adata.layers[gene_activity_layer]
        ga_genes = atac_adata.var_names.astype(str).values

    if atac_cluster_key not in atac_adata.obs:
        raise ValueError(f"atac_adata.obs['{atac_cluster_key}'] not found")
    atac_clusters = atac_adata.obs[atac_cluster_key].astype(str).values
    ga_centroids = pd.DataFrame(ga_matrix, index=atac_clusters, columns=ga_genes).groupby(level=0).mean()

    # 3. Align genes (intersection)
    common_genes = rna_centroids.columns.intersection(ga_centroids.columns)
    if len(common_genes) == 0:
        raise ValueError("No common genes between RNA var_names and ATAC gene activity var_names")
    rna_aligned = rna_centroids[common_genes].values
    ga_aligned = ga_centroids[common_genes].values

    # 4. Correlate RNA clusters × ATAC clusters
    from scipy.stats import pearsonr
    n_rna, n_atac = rna_aligned.shape[0], ga_aligned.shape[0]
    rows = []
    for i in range(n_rna):
        for j in range(n_atac):
            r, _ = pearsonr(rna_aligned[i], ga_aligned[j])
            rows.append({
                'rna_cluster': rna_centroids.index[i],
                'atac_cluster': ga_centroids.index[j],
                'rna_atac_correlation': r if not np.isnan(r) else 0.0,
            })
    df = pd.DataFrame(rows)

    # 5. ATAC ↔ methylation via peak overlap (if meth_adata given)
    if meth_adata is not None:
        if meth_cluster_key not in meth_adata.obs:
            raise ValueError(f"meth_adata.obs['{meth_cluster_key}'] not found")
        # ATAC peaks from atac_adata.var_names (format 'chr_start_end' or 'chr:start-end')
        atac_peaks = RegionSet.from_var_names(atac_adata.var_names)
        # Meth regions from meth_adata.var_names
        meth_regions = RegionSet.from_var_names(meth_adata.var_names)
        i_ov, j_ov = atac_peaks.overlap(meth_regions)
        # Count overlaps per atac_cluster × meth_cluster
        meth_clusters = meth_adata.obs[meth_cluster_key].astype(str).values
        ov_df = pd.DataFrame({'atac_idx': i_ov, 'meth_idx': j_ov})
        ov_df['atac_cluster'] = atac_clusters[ov_df['atac_idx'].values]
        ov_df['meth_cluster'] = meth_clusters[ov_df['meth_idx'].values]
        overlap_counts = ov_df.groupby(['atac_cluster', 'meth_cluster']).size().reset_index(name='atac_meth_n_overlaps')
        df = df.merge(overlap_counts, on='atac_cluster', how='left')
        df['atac_meth_n_overlaps'] = df['atac_meth_n_overlaps'].fillna(0).astype(int)
        df['matched'] = (df['rna_atac_correlation'] >= min_correlation) & (df['atac_meth_n_overlaps'] > 0)
    else:
        df['meth_cluster'] = None
        df['atac_meth_n_overlaps'] = 0
        df['matched'] = df['rna_atac_correlation'] >= min_correlation

    return df.sort_values(['rna_cluster', 'atac_cluster']).reset_index(drop=True)