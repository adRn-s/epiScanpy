"""TF hypothesis support from motif accessibility, expression, and methylation."""
from typing import List, Optional
import warnings
import numpy as np
import pandas as pd
import anndata as ad
from collections import defaultdict

from .._regions import RegionSet


def tf_support(
    atac_adata: ad.AnnData,
    tf_names: List[str],
    genome: str,
    rna_adata: Optional[ad.AnnData] = None,
    meth_adata: Optional[ad.AnnData] = None,
    gtf_file: Optional[str] = None,
    cluster_key: str = "leiden",
    cluster: Optional[str] = None,
    release: str = "JASPAR2022",
    alpha: float = 0.05,
) -> pd.DataFrame:
    """
    Evaluate TF hypothesis from three independent layers:
    1. Motif accessible in ATAC? (motif_enrichment on DA peaks in `cluster`)
    2. TF expressed in RNA? (mean RNA expression in matching cluster)
    3. Target regions hypomethylated? (meth overlap with peaks containing motif)
    """
    # 1. Run motif search + enrichment on atac_adata
    with warnings.catch_warnings():
        warnings.simplefilter('ignore')
        import episcanpy as epi
        epi.tl.search_motifs(atac_adata, tf_names=tf_names, release=release)
        epi.tl.motif_enrichment(atac_adata, alpha=alpha)

    results = []
    
    # motif_enrichment writes to adata.uns['motif_enrichment']['results'][group]
    # search_motifs writes to adata.uns['motif_search']
    
    motif_enrich_results = atac_adata.uns.get('motif_enrichment', {}).get('results', {})
    search_res = atac_adata.uns.get('motif_search', {}).get('results', [])
    tf_motifs = atac_adata.uns.get('motif_search', {}).get('tf_motifs', [])

    clusters = sorted(atac_adata.obs[cluster_key].astype(str).unique())
    clusters_to_test = [cluster] if cluster is not None else clusters

    for cl in clusters_to_test:
        if cl not in clusters:
            continue
            
        group_motif_res = motif_enrich_results.get(cl)
        
        for tf_name in tf_names:
            tf_motif = next((m for m in tf_motifs if m.name == tf_name), None)
            if tf_motif is None:
                continue
            
            # Layer 1: motif enriched in this cluster?
            enriched = False
            if group_motif_res is not None:
                tf_res = group_motif_res[group_motif_res['tf_name'] == tf_name]
                if not tf_res.empty:
                    # check pval_corr_bh or pval? alpha is significance threshold
                    pval = tf_res['pval'].iloc[0]
                    enriched = pval < alpha

            # Layer 2: TF expressed in RNA?
            expressed = False
            if rna_adata is not None and tf_name in rna_adata.var_names:
                if cluster_key in rna_adata.obs:
                    cells = rna_adata.obs[cluster_key].astype(str) == cl
                    if cells.any():
                        tf_expr = rna_adata[cells, tf_name].X
                        # Handle sparse
                        if hasattr(tf_expr, 'mean'):
                            mean_expr = tf_expr.mean()
                        else:
                            mean_expr = np.mean(tf_expr)
                        expressed = mean_expr > 0

            # Layer 3: target regions hypomethylated?
            hypomethylated = False
            if meth_adata is not None:
                # peaks that have this motif
                motif_idx = tf_motif.base_id
                motif_peaks_idx = [r['feature_idx'] for r in search_res if r['motif_idx'] == motif_idx]
                if motif_peaks_idx:
                    peak_names = [atac_adata.var_names[i] for i in motif_peaks_idx]
                    try:
                        peak_rs = RegionSet.from_var_names(peak_names)
                        meth_rs = RegionSet.from_var_names(meth_adata.var_names)
                        i_ov, j_ov = peak_rs.overlap(meth_rs)
                        if len(i_ov) > 0:
                            meth_vals = meth_adata.X[:, j_ov]
                            if hasattr(meth_vals, 'toarray'):
                                meth_vals = meth_vals.toarray()
                            mean_meth = meth_vals.mean()
                            hypomethylated = mean_meth < 0.5
                    except ValueError:
                        pass # Ignore parsing errors in regions

            support = int(enriched) + int(expressed) + int(hypomethylated)
            results.append({
                'tf': tf_name,
                'cluster': cl,
                'motif_enriched': enriched,
                'tf_expressed': expressed,
                'targets_hypomethylated': hypomethylated,
                'support': support,
            })
    return pd.DataFrame(results)
