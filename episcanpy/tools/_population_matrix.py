"""Per-population multimodal feature matrix."""
from typing import List, Optional

import numpy as np
import pandas as pd


def _profile(adata, cluster_key, cluster, features, aggregate):
    if cluster_key not in adata.obs:
        raise ValueError(f"obs[{cluster_key!r}] not found")
    cells = (adata.obs[cluster_key].astype(str) == str(cluster)).to_numpy()
    if not cells.any():
        raise ValueError(f"cluster {cluster!r} not found in obs[{cluster_key!r}]")
    X = adata.X[cells]
    X = X.toarray() if hasattr(X, "toarray") else np.asarray(X)
    cols = adata.var_names.get_indexer(features)
    vals = X[:, cols].astype(float)
    return vals.mean(0) if aggregate == "mean" else vals.sum(0)


def population_matrix(
    mdata,
    pop_map: pd.DataFrame,
    rna_key: str = "rna",
    atac_key: str = "atac",
    meth_key: str = "meth",
    rna_cluster_key: str = "leiden",
    atac_cluster_key: str = "leiden",
    meth_cluster_key: str = "leiden",
    features: Optional[List[str]] = None,
    aggregate: str = "mean",
) -> pd.DataFrame:
    """Population x (modality, feature) matrix from matched populations.

    `pop_map` is the output of ``match_populations``; only rows with
    ``matched == True`` are used. For each, cells of the RNA / ATAC / methylation
    cluster are aggregated (``mean`` or ``sum``) per feature. A modality is
    included when its key is in `mdata.mod` (methylation also needs a non-null
    ``meth_cluster``).

    All included modalities must share one feature space, i.e. the same
    ``var_names`` (e.g. gene-level: RNA expression, ``geneactivity`` accessibility,
    gene-level methylation). `features` defaults to the features present in every
    included modality (``ValueError`` if none). Rows are labelled ``rna|atac|meth``.
    """
    if aggregate not in ("mean", "sum"):
        raise ValueError("aggregate must be 'mean' or 'sum'")
    matched = pop_map[pop_map["matched"]]
    if matched.empty:
        return pd.DataFrame()

    mods = {"rna": (rna_key, rna_cluster_key, "rna_cluster"), "atac": (atac_key, atac_cluster_key, "atac_cluster")}
    if meth_key in mdata.mod and matched["meth_cluster"].notna().all():
        mods["meth"] = (meth_key, meth_cluster_key, "meth_cluster")
    for name, (key, _, _) in mods.items():
        if key not in mdata.mod:
            raise ValueError(f"modality {key!r} not in mdata")

    shared = None
    for key, _, _ in mods.values():
        names = pd.Index(mdata.mod[key].var_names.astype(str))
        shared = names if shared is None else shared.intersection(names)
    feats = list(features) if features is not None else [f for f in mdata.mod[mods["rna"][0]].var_names.astype(str) if f in shared]
    missing = [f for f in feats if f not in shared]
    if not feats or missing:
        raise ValueError(f"features not shared by all modalities: {missing or 'no shared features'}")

    rows, labels = [], []
    for _, r in matched.iterrows():
        row = {}
        for name, (key, ckey, col) in mods.items():
            vals = _profile(mdata.mod[key], ckey, r[col], feats, aggregate)
            row.update({(name, f): v for f, v in zip(feats, vals)})
        rows.append(row)
        labels.append("|".join(str(r[c]) for _, _, c in mods.values()))
    out = pd.DataFrame(rows, index=labels)
    out.columns = pd.MultiIndex.from_tuples(out.columns, names=["modality", "feature"])
    return out
