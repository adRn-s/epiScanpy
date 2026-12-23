import numpy as np
import pandas as pd
from anndata import AnnData
from scipy.sparse import csr_matrix

from ._regions import RegionSet

MODES = ("overlap", "insertion")

def _read_fragments(fragments):
    """Read ``chrom start end barcode [count]`` fragments; the count column is ignored."""
    return pd.read_csv(
        fragments, sep="\t", header=None, usecols=[0, 1, 2, 3],
        names=["chrom", "start", "end", "barcode"], comment="#",
        dtype={"chrom": str, "barcode": str},
    )


def _cells_of(frags, barcodes):
    """Per-fragment cell indices and the sorted unique barcodes behind them.

    Returns ``(cell_of, cells, frags)``; ``frags`` is the barcode-filtered frame.
    """
    if barcodes is None:
        cells = np.sort(frags["barcode"].unique())
    else:
        cells = np.asarray(list(barcodes), dtype=str)
        if len(np.unique(cells)) != len(cells):
            raise ValueError("barcodes must be unique")
        frags = frags[frags["barcode"].isin(cells)]
    cell_index = pd.Series(np.arange(len(cells)), index=cells)
    cell_of = cell_index.reindex(frags["barcode"]).to_numpy()
    return cell_of, cells, frags


def _count_index_pairs(chrom, start, end, cell_of, regions, mode):
    """
    Index pairs ``(f_idx, r_idx)`` mapping each counted fragment to a region.

    ``f_idx`` indexes into ``cell_of`` (one entry per fragment), so
    ``cell_of[f_idx]`` gives the cell of each count.
    """
    if mode == "overlap":
        # one count per fragment that overlaps a region; touching is not overlapping
        if len(cell_of):
            f_idx, r_idx = RegionSet(chrom, start, end).overlap(regions)
        else:
            f_idx = r_idx = np.empty(0, np.int64)
    else:
        # an end at `p` counts as the length-1 interval [p, p+1), inside [start, end)
        both = pd.concat([pd.DataFrame({"chrom": chrom, "p": start}),
                          pd.DataFrame({"chrom": chrom, "p": end})])
        n = len(cell_of)
        if n:
            e_idx, r_idx = RegionSet(both["chrom"], both["p"], both["p"] + 1).overlap(regions)
            f_idx = e_idx % n  # first n rows are starts, next n are ends
        else:
            f_idx = r_idx = np.empty(0, np.int64)
    return f_idx, r_idx


def _count_anndata(f_idx, r_idx, cell_of, cells, regions):
    """Build the counts ``AnnData`` from index pairs over ``cell_of``."""
    X = csr_matrix(
        (np.ones(len(f_idx), dtype=np.int64), (cell_of[f_idx], r_idx)),
        shape=(len(cells), len(regions)),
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

    frags = _read_fragments(fragments)
    cell_of, cells, frags = _cells_of(frags, barcodes)
    f_idx, r_idx = _count_index_pairs(frags["chrom"], frags["start"], frags["end"],
                                      cell_of, regions, mode)
    return _count_anndata(f_idx, r_idx, cell_of, cells, regions)


class FragmentSet:
    """
    A set of fragments: parallel ``chrom``/``start``/``end`` arrays with optional barcodes.

    Layer-1 object over fragment intervals, like :class:`~episcanpy.RegionSet` is over
    regions. Coordinates are BED (0-based, half-open), as in
    :func:`~episcanpy.count_features`.
    """

    def __init__(self, chrom, start, end, barcodes=None):
        chrom = np.asarray(chrom, dtype=str)
        start = np.asarray(start, dtype=int)
        end = np.asarray(end, dtype=int)
        if chrom.ndim != 1 or start.ndim != 1 or end.ndim != 1:
            raise ValueError("chrom, start and end must be 1-dimensional")
        if not (len(chrom) == len(start) == len(end)):
            raise ValueError("chrom, start and end must have the same length")
        if np.any(start < 0):
            raise ValueError("starts must be non-negative")
        if np.any(end <= start):
            raise ValueError("ends must be greater than starts")
        if barcodes is not None:
            barcodes = np.asarray(barcodes, dtype=str)
            if barcodes.ndim != 1:
                raise ValueError("barcodes must be 1-dimensional")
            if len(barcodes) != len(chrom):
                raise ValueError("barcodes must have the same length as the fragments")
        self.chrom, self.start, self.end, self.barcodes = chrom, start, end, barcodes

    def __len__(self):
        return len(self.chrom)

    def __repr__(self):
        return f"FragmentSet with {len(self)} fragments"

    @classmethod
    def from_fragments(cls, file):
        """Read a fragments file: columns ``chrom start end barcode [count]``, tab-separated."""
        frags = _read_fragments(file)
        return cls(frags["chrom"], frags["start"], frags["end"], barcodes=frags["barcode"])

    def count(self, regions, mode="overlap", barcodes=None):
        """
        Count fragments per cell (barcode) and region, like :func:`~episcanpy.count_features`.

        Parameters
        ----------
        regions
            :class:`~episcanpy.RegionSet`. Its order becomes the order of ``var``.
            ``var_names`` are ``chrom:start-end`` (or the region names if given).
        mode
            ``"overlap"``: one count per fragment that overlaps a region.
            A fragment that only touches a region (``end == region.start``) does
            not overlap it.
            ``"insertion"``: one count for each fragment end (``start`` and
            ``end``) that lies in a region ``[start, end)``. A fragment with both
            ends in the same region counts twice.
        barcodes
            Optional list of barcodes to keep. These become ``obs`` in the given
            order, so cells with no counts stay in. Default: every barcode,
            sorted.

        Returns
        -------
        AnnData with ``X`` a ``csr_matrix`` of ``int64`` counts (cells × regions).
        """
        if mode not in MODES:
            raise ValueError(f"mode must be one of {MODES}, got {mode!r}")
        if barcodes is None:
            barcodes = self.barcodes
        if barcodes is None:
            cells = np.asarray([], dtype=str)
            cell_of = np.asarray([], dtype=int)
        else:
            cells = np.sort(np.unique(barcodes))
            cell_index = pd.Series(np.arange(len(cells)), index=cells)
            cell_of = cell_index.reindex(barcodes).to_numpy()
        f_idx, r_idx = _count_index_pairs(self.chrom, self.start, self.end,
                                          cell_of, regions, mode)
        return _count_anndata(f_idx, r_idx, cell_of, cells, regions)

    def to_dataframe(self):
        """Fragments as a DataFrame with columns ``[chrom, start, end, barcode]``."""
        return pd.DataFrame({"chrom": self.chrom, "start": self.start, "end": self.end,
                             "barcode": self.barcodes})


