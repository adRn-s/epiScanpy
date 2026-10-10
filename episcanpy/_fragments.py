import numpy as np
import pandas as pd
from anndata import AnnData
from scipy.sparse import csr_matrix

from ._regions import RegionSet

MODES = ("overlap", "insertion")


def count_features(fragments, regions, mode="overlap", barcodes=None):
    """
    Count fragments per cell (barcode) and region.

    Replaces the counting step of ``epi.ct.peak_mtx`` for any region list. Plain
    numpy and pandas; the whole fragment file is read into memory.

    Parameters
    ----------
    fragments
        Path to a tab-separated fragments file (``.gz`` allowed), columns
        ``chrom start end barcode [count]``; lines starting with ``#`` are
        skipped. The ``count`` column is ignored, like ``peak_mtx`` does.
        Coordinates are BED (0-based, half-open).
    regions
        :class:`~episcanpy.RegionSet`. Its order becomes the order of ``var``.
        ``var_names`` are ``chrom:start-end`` (or the region names if given).
    mode
        ``"overlap"``: one count per fragment that overlaps a region.
        A fragment that only touches a region (``end == region.start``) does
        not overlap it. Same as ``peak_mtx(mode="overlap")`` and SnapATAC2
        ``counting_strategy="fragment"``.
        ``"insertion"``: one count for each fragment end (``start`` and
        ``end``) that lies in a region ``[start, end)``. A fragment with both
        ends in the same region counts twice. Same as
        ``peak_mtx(mode="transposition")``; SnapATAC2 has no equivalent.
    barcodes
        Optional list of barcodes to keep. These become ``obs`` in the given
        order, so cells with no counts stay in. Default: every barcode in the
        file, sorted.

    Returns
    -------
    AnnData with ``X`` a ``csr_matrix`` of ``int64`` counts (cells × regions).
    """
    if mode not in MODES:
        raise ValueError(f"mode must be one of {MODES}, got {mode!r}")

    frags = pd.read_csv(
        fragments, sep="\t", header=None, usecols=[0, 1, 2, 3],
        names=["chrom", "start", "end", "barcode"], comment="#",
        dtype={"chrom": str, "barcode": str},
    )

    if barcodes is None:
        cells = np.sort(frags["barcode"].unique())
    else:
        cells = np.asarray(list(barcodes), dtype=str)
        if len(np.unique(cells)) != len(cells):
            raise ValueError("barcodes must be unique")
        frags = frags[frags["barcode"].isin(cells)]
    cell_index = pd.Series(np.arange(len(cells)), index=cells)
    cell_of = cell_index.reindex(frags["barcode"]).to_numpy()

    if mode == "overlap":
        queries = RegionSet(frags["chrom"], frags["start"], frags["end"]) if len(frags) else None
        f_idx, r_idx = (np.empty(0, np.int64),) * 2 if queries is None else queries.overlap(regions)
        # one count per (fragment, region) pair
    else:
        # an end at `p` is the length-1 interval [p, p+1): inside [start, end) iff start <= p < end
        both = pd.concat([frags[["chrom", "start"]].rename(columns={"start": "p"}),
                          frags[["chrom", "end"]].rename(columns={"end": "p"})])
        n = len(frags)
        queries = RegionSet(both["chrom"], both["p"], both["p"] + 1) if n else None
        e_idx, r_idx = (np.empty(0, np.int64),) * 2 if queries is None else queries.overlap(regions)
        f_idx = e_idx % n if n else e_idx  # first n rows are starts, next n are ends

    n_cells, n_regions = len(cells), len(regions)
    X = csr_matrix(
        (np.ones(len(f_idx), dtype=np.int64), (cell_of[f_idx], r_idx)),
        shape=(n_cells, n_regions),
    )
    X.sum_duplicates()  # several fragments of one cell in one region add up

    var_names = regions.names if regions.names is not None else regions.to_var_names()
    return AnnData(
        X,
        obs=pd.DataFrame(index=pd.Index(cells, name=None)),
        var=pd.DataFrame(
            {"chr": regions.chrom, "start": regions.start, "stop": regions.end},
            index=pd.Index(var_names),
        ),
    )
