"""Time-course helpers: timepoint metadata, pseudotime, pseudo-bulk trend test."""

import numpy as np
import pandas as pd
import scanpy as sc
from scipy import sparse, stats
from scipy.sparse.csgraph import connected_components


def set_timepoints(adata, time_key, order):
    """Declare `adata.obs[time_key]` as an ordered time-point column.

    Stores an ordered categorical in `obs[time_key]` and the schema
    `uns["timecourse"] = {"key": time_key, "order": [...]}`.
    """
    if time_key not in adata.obs:
        raise ValueError(f"obs[{time_key!r}] not found")
    order = [str(o) for o in order]
    values = adata.obs[time_key].astype(str)
    unknown = sorted(set(values) - set(order))
    if unknown:
        raise ValueError(f"time points {unknown} missing from order {order}")
    adata.obs[time_key] = pd.Categorical(values, categories=order, ordered=True)
    adata.uns["timecourse"] = {"key": time_key, "order": order}


def pseudotime(adata, n_dcs=10):
    """Diffusion pseudotime rooted from the earliest time point.

    Needs `set_timepoints` and `sc.pp.neighbors`. The root is the cell of the
    earliest time point that is farthest (diffusion space) from the centroid of
    the last time point. Result: `obs["dpt_pseudotime"]`.
    """
    if "timecourse" not in adata.uns:
        raise ValueError("call set_timepoints first")
    if "neighbors" not in adata.uns:
        raise ValueError("compute neighbors first (sc.pp.neighbors)")
    key, order = adata.uns["timecourse"]["key"], adata.uns["timecourse"]["order"]
    present = [o for o in order if (adata.obs[key].astype(str) == o).any()]
    if len(present) < 2:
        raise ValueError("need at least two time points present in obs")
    ckey = adata.uns["neighbors"].get("connectivities_key", "connectivities")
    n_comp = connected_components(adata.obsp[ckey], directed=False)[0]
    if n_comp > 1:
        raise ValueError(
            f"neighbor graph has {n_comp} components; dpt is undefined across "
            "them, increase n_neighbors"
        )
    if "X_diffmap" not in adata.obsm:
        sc.tl.diffmap(adata)
    dc = np.asarray(adata.obsm["X_diffmap"])[:, 1:n_dcs]
    t = adata.obs[key].astype(str).to_numpy()
    first = np.flatnonzero(t == present[0])
    centroid = dc[t == present[-1]].mean(axis=0)
    adata.uns["iroot"] = int(first[np.argmax(np.linalg.norm(dc[first] - centroid, axis=1))])
    sc.tl.dpt(adata, n_dcs=n_dcs)


def _dense(x):
    return x.toarray() if sparse.issparse(x) else np.asarray(x)


def pseudobulk_trend(adata, pseudotime_key="dpt_pseudotime", n_bins=5,
                     group_key=None, min_cells=3):
    """Per-feature trend along pseudotime from pseudo-bulk profiles.

    Cells are cut into `n_bins` pseudotime quantile bins; each (group, bin)
    with at least `min_cells` cells gives one pseudo-bulk profile (mean of `X`,
    so methylation fractions stay fractions). Each feature's profiles are
    Spearman-correlated with the bin's mean pseudotime; p-values are
    Benjamini-Hochberg adjusted. `delta` = last-bin mean minus first-bin mean.
    """
    if pseudotime_key not in adata.obs:
        raise ValueError(f"obs[{pseudotime_key!r}] not found")
    obs = pd.DataFrame({"pt": adata.obs[pseudotime_key].to_numpy(float)})
    obs["group"] = adata.obs[group_key].astype(str).to_numpy() if group_key else "all"
    ok = np.isfinite(obs["pt"].to_numpy())
    obs["bin"] = -1
    obs.loc[ok, "bin"] = pd.qcut(obs.loc[ok, "pt"], n_bins, labels=False, duplicates="drop")
    X = _dense(adata.X).astype(float)
    rows, pts, bins = [], [], []
    for (_, b), idx in obs[obs["bin"] >= 0].groupby(["group", "bin"]).groups.items():
        pos = obs.index.get_indexer(idx)
        if len(pos) < min_cells:
            continue
        rows.append(X[pos].mean(axis=0))
        pts.append(obs["pt"].iloc[pos].mean())
        bins.append(b)
    n = len(rows)
    if n < 3:
        raise ValueError(f"need >=3 pseudo-bulk profiles, got {n}")
    P, pt, bins = np.vstack(rows), np.asarray(pts), np.asarray(bins)
    with np.errstate(invalid="ignore", divide="ignore"):
        rp = stats.rankdata(P, axis=0) - (n + 1) / 2
        rt = stats.rankdata(pt) - (n + 1) / 2
        rho = (rp * rt[:, None]).sum(0) / np.sqrt((rp**2).sum(0) * (rt**2).sum())
        tstat = rho * np.sqrt((n - 2) / (1 - rho**2))
    pval = 2 * stats.t.sf(np.abs(tstat), n - 2)
    pval[np.abs(rho) == 1] = 0.0
    pval[~np.isfinite(rho)] = np.nan
    padj = np.full_like(pval, np.nan)
    good = np.isfinite(pval)
    padj[good] = stats.false_discovery_control(pval[good], method="bh")
    delta = P[bins == bins.max()].mean(0) - P[bins == bins.min()].mean(0)
    return pd.DataFrame({"rho": rho, "pval": pval, "padj": padj, "delta": delta},
                        index=adata.var_names)
