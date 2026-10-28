"""Methylation state at ATAC peaks with vs without a TF motif."""
from typing import Optional

import numpy as np
import pandas as pd
import anndata as ad
from scipy.stats import mannwhitneyu
from statsmodels.stats.multitest import multipletests

from .._regions import RegionSet


def motif_methylation(
    atac_adata: ad.AnnData,
    meth_adata: ad.AnnData,
    cluster_key: Optional[str] = None,
    min_peaks: int = 10,
) -> pd.DataFrame:
    """Is methylation lower (or higher) at peaks that carry a TF's motif?

    Needs ``epi.tl.search_motifs`` run on `atac_adata`. Peaks (``atac_adata.var_names``)
    and methylation regions (``meth_adata.var_names``) must be coordinate names.
    A peak's methylation is the mean over the methylation regions that overlap it
    (peaks without overlap are dropped). Per TF and group, the peaks with a motif hit
    are compared with all other peaks (two-sided Mann-Whitney U).

    Groups are the values of ``meth_adata.obs[cluster_key]``; with ``cluster_key=None``
    all methylation cells form one group ``"all"``. TFs with fewer than `min_peaks`
    peaks with or without a hit in a group are skipped. P-values are BH-adjusted over
    all rows returned.

    Returns columns ``tf, motif, group, n_with, n_without, meth_with, meth_without, delta,
    pval, pval_corr_bh``; ``delta = meth_with - meth_without`` (negative: motif peaks
    are hypomethylated), sorted by ``pval``.
    """
    if "motif_search" not in atac_adata.uns:
        raise ValueError("run epi.tl.search_motifs on atac_adata first")
    motifs = atac_adata.uns["motif_search"]["tf_motifs"]
    hits = atac_adata.uns["motif_search"]["results"]

    peaks = RegionSet.from_var_names(atac_adata.var_names)
    regions = RegionSet.from_var_names(meth_adata.var_names)
    pi, ri = peaks.overlap(regions)
    if len(pi) == 0:
        raise ValueError("no overlap between atac_adata and meth_adata features")
    covered = np.unique(pi)

    if cluster_key is None:
        groups = {"all": np.ones(meth_adata.n_obs, bool)}
    else:
        if cluster_key not in meth_adata.obs:
            raise ValueError(f"obs[{cluster_key!r}] not found in meth_adata")
        lab = meth_adata.obs[cluster_key].astype(str).to_numpy()
        groups = {g: lab == g for g in pd.unique(lab)}

    X = meth_adata.X
    has_motif = {}
    for h in hits:
        has_motif.setdefault(h["motif_idx"], set()).add(h["feature_idx"])

    rows = []
    for g, cells in groups.items():
        region_mean = np.asarray(X[cells].mean(0)).ravel()
        peak_meth = pd.Series(region_mean[ri]).groupby(pi).mean().reindex(covered).to_numpy()
        for mi, m in enumerate(motifs):
            with_mask = np.isin(covered, list(has_motif.get(mi, ())))
            a, b = peak_meth[with_mask], peak_meth[~with_mask]
            a, b = a[~np.isnan(a)], b[~np.isnan(b)]
            if len(a) < min_peaks or len(b) < min_peaks:
                continue
            rows.append(
                {
                    "tf": m.name,
                    "motif": m.base_id,
                    "group": g,
                    "n_with": len(a),
                    "n_without": len(b),
                    "meth_with": float(a.mean()),
                    "meth_without": float(b.mean()),
                    "delta": float(a.mean() - b.mean()),
                    "pval": float(mannwhitneyu(a, b, alternative="two-sided").pvalue),
                }
            )
    out = pd.DataFrame(
        rows,
        columns=["tf", "motif", "group", "n_with", "n_without", "meth_with", "meth_without", "delta", "pval"],
    )
    out["pval_corr_bh"] = multipletests(out["pval"], method="fdr_bh")[1] if len(out) else []
    return out.sort_values("pval", kind="stable").reset_index(drop=True)
