"""TF hypothesis support from motif accessibility, expression, and methylation."""
from typing import List, Optional

import numpy as np
import pandas as pd
import anndata as ad

from .._regions import RegionSet


def _mean(adata, cells, cols):
    X = adata.X[cells][:, cols]
    return float((X.toarray() if hasattr(X, "toarray") else np.asarray(X)).mean())


def tf_support(
    atac_adata: ad.AnnData,
    tf_names: List[str],
    rna_adata: Optional[ad.AnnData] = None,
    meth_adata: Optional[ad.AnnData] = None,
    cluster_key: str = "leiden",
    cluster: Optional[str] = None,
    alpha: float = 0.05,
    meth_threshold: float = 0.5,
) -> pd.DataFrame:
    """Three independent layers of support for "TF drives this population".

    TF names match case-insensitively (JASPAR spells ``SPI1`` as ``Spi1``).

    Needs ``epi.tl.search_motifs`` and ``epi.tl.motif_enrichment`` (which needs
    ``rank_features_groups`` on ATAC peaks) to have run on `atac_adata`; the
    enrichment groups are the clusters tested. RNA and methylation cells are
    selected by ``obs[cluster_key] == cluster``, so cluster labels must be shared
    across modalities (see ``match_populations``).

    1. ``motif_enriched``: TF motif BH-adjusted enrichment p < `alpha` in the
       cluster's differential peaks.
    2. ``tf_expressed``: mean RNA expression of the TF gene > 0 in the cluster.
    3. ``targets_hypomethylated``: mean methylation of the methylation regions
       overlapping the TF's motif-hit peaks, in the cluster's cells, < `meth_threshold`.

    Missing RNA / methylation input gives False for that layer. Returns one row per
    (TF, cluster) with ``support`` = number of true layers (0-3).
    """
    if "motif_enrichment" not in atac_adata.uns or "motif_search" not in atac_adata.uns:
        raise ValueError("run epi.tl.search_motifs and epi.tl.motif_enrichment on atac_adata first")
    enrich = atac_adata.uns["motif_enrichment"]["results"]
    motifs = atac_adata.uns["motif_search"]["tf_motifs"]
    hits = atac_adata.uns["motif_search"]["results"]
    clusters = [str(cluster)] if cluster is not None else [str(c) for c in enrich]
    unknown = [c for c in clusters if c not in {str(k) for k in enrich}]
    if unknown:
        raise ValueError(f"clusters {unknown} not in motif_enrichment results")
    enrich = {str(k): v for k, v in enrich.items()}

    meth_regions = RegionSet.from_var_names(meth_adata.var_names) if meth_adata is not None else None
    rows = []
    for cl in clusters:
        for tf in tf_names:
            idx = [i for i, m in enumerate(motifs) if m.name.lower() == tf.lower()]
            if not idx:
                raise ValueError(f"TF {tf!r} not among searched motifs")
            df = enrich[cl]
            hit = df[(df["tf_name"].str.lower() == tf.lower()) & (df["pval_corr_bh"] < alpha)]
            enriched = len(hit) > 0

            expressed = False
            if rna_adata is not None:
                cols = np.flatnonzero(rna_adata.var_names.str.lower() == tf.lower())
                cells = (rna_adata.obs[cluster_key].astype(str) == cl).to_numpy()
                if len(cols) and cells.any():
                    expressed = _mean(rna_adata, cells, cols) > 0

            hypo = False
            if meth_adata is not None:
                peaks = sorted({h["feature_idx"] for h in hits if h["motif_idx"] in idx})
                if peaks:
                    pk = RegionSet.from_var_names(atac_adata.var_names[peaks])
                    _, j = pk.overlap(meth_regions)
                    cells = (meth_adata.obs[cluster_key].astype(str) == cl).to_numpy()
                    if len(j) and cells.any():
                        hypo = _mean(meth_adata, cells, np.unique(j)) < meth_threshold

            rows.append(
                {
                    "tf": tf,
                    "cluster": cl,
                    "motif_enriched": enriched,
                    "tf_expressed": expressed,
                    "targets_hypomethylated": hypo,
                    "support": int(enriched) + int(expressed) + int(hypo),
                }
            )
    return pd.DataFrame(rows)
