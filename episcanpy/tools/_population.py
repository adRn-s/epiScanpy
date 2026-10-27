"""Population-level multimodal matching."""
from typing import Optional

import numpy as np
import pandas as pd
import anndata as ad

from .._regions import RegionSet


def _dense(x):
    return x.toarray() if hasattr(x, "toarray") else np.asarray(x)


def _centroids(adata, key):
    if key not in adata.obs:
        raise ValueError(f"obs[{key!r}] not found")
    labels = adata.obs[key].astype(str).to_numpy()
    return pd.DataFrame(_dense(adata.X).astype(float)).groupby(labels).mean().set_axis(
        adata.var_names.astype(str), axis=1
    )


def _pearson(a, b):
    """Pearson r between rows of a (n,k) and rows of b (m,k) -> (n,m); constant rows give 0."""
    a = a - a.mean(1, keepdims=True)
    b = b - b.mean(1, keepdims=True)
    den = np.sqrt((a**2).sum(1))[:, None] * np.sqrt((b**2).sum(1))[None, :]
    with np.errstate(invalid="ignore", divide="ignore"):
        r = (a @ b.T) / den
    return np.nan_to_num(r, nan=0.0)


def match_populations(
    rna_adata: ad.AnnData,
    atac_adata: ad.AnnData,
    meth_adata: Optional[ad.AnnData] = None,
    gene_activity: Optional[ad.AnnData] = None,
    rna_cluster_key: str = "leiden",
    atac_cluster_key: str = "leiden",
    meth_cluster_key: str = "leiden",
    min_correlation: float = 0.3,
) -> pd.DataFrame:
    """Match cell populations across RNA, ATAC and optional methylation.

    RNA <-> ATAC: Pearson correlation of cluster centroids over the genes shared by
    `rna_adata.var_names` and `gene_activity.var_names`. `gene_activity` is the
    genes x cells AnnData returned by ``epi.tl.geneactivity(atac_adata, ...)``; it
    must have the same cells (same ``obs_names``, same order) as `atac_adata`.

    ATAC <-> methylation: peaks (`atac_adata.var_names`) and methylation regions
    (`meth_adata.var_names`) must be coordinate names (``chr1:100-200`` or
    ``chr1_100_200``). Over the (peak, region) pairs that overlap, the centroid
    accessibility of an ATAC cluster is correlated with the centroid methylation
    of each methylation cluster; the methylation cluster with the most negative r
    is assigned (accessible = hypomethylated). At least 3 overlapping pairs are needed.

    Returns one row per (RNA cluster, ATAC cluster) pair with columns
    ``rna_cluster, atac_cluster, rna_atac_correlation, meth_cluster,
    atac_meth_correlation, atac_meth_n_overlaps, matched``. ``matched`` requires
    ``rna_atac_correlation >= min_correlation`` and, with methylation,
    ``atac_meth_correlation <= -min_correlation``.
    """
    if gene_activity is None:
        raise ValueError("gene_activity is required: pass the AnnData returned by epi.tl.geneactivity")
    if not gene_activity.obs_names.equals(atac_adata.obs_names):
        raise ValueError("gene_activity must have the same obs_names (same order) as atac_adata")
    if atac_cluster_key not in atac_adata.obs:
        raise ValueError(f"obs[{atac_cluster_key!r}] not found")
    ga = gene_activity.copy()
    ga.obs[atac_cluster_key] = atac_adata.obs[atac_cluster_key].to_numpy()

    rna_c = _centroids(rna_adata, rna_cluster_key)
    ga_c = _centroids(ga, atac_cluster_key)
    genes = rna_c.columns.intersection(ga_c.columns)
    if len(genes) == 0:
        raise ValueError("no common genes between rna_adata.var_names and gene_activity.var_names")
    r_rna_atac = _pearson(rna_c[genes].to_numpy(), ga_c[genes].to_numpy())

    atac_clusters = ga_c.index.to_numpy()
    meth_best = {a: (None, np.nan, 0) for a in atac_clusters}
    if meth_adata is not None:
        peaks = RegionSet.from_var_names(atac_adata.var_names)
        regions = RegionSet.from_var_names(meth_adata.var_names)
        i, j = peaks.overlap(regions)
        if len(i) < 3:
            raise ValueError(f"need >=3 overlapping peak/region pairs, got {len(i)}")
        atac_c = _centroids(atac_adata, atac_cluster_key)
        meth_c = _centroids(meth_adata, meth_cluster_key)
        r = _pearson(atac_c.to_numpy()[:, i], meth_c.to_numpy()[:, j])
        for ai, a in enumerate(atac_c.index):
            mi = int(np.argmin(r[ai]))
            meth_best[a] = (meth_c.index[mi], float(r[ai, mi]), len(i))

    rows = []
    for ri, rc in enumerate(rna_c.index):
        for ai, a in enumerate(atac_clusters):
            m, mr, n = meth_best[a]
            r_ra = float(r_rna_atac[ri, ai])
            ok = r_ra >= min_correlation and (meth_adata is None or mr <= -min_correlation)
            rows.append(
                {
                    "rna_cluster": rc,
                    "atac_cluster": a,
                    "rna_atac_correlation": r_ra,
                    "meth_cluster": m,
                    "atac_meth_correlation": mr,
                    "atac_meth_n_overlaps": n,
                    "matched": bool(ok),
                }
            )
    return pd.DataFrame(rows)
