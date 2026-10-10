import re

import numpy as np
import pandas as pd

_VAR_NAME = re.compile(r"^(?P<chrom>.+?)[:_](?P<start>\d+)[-_](?P<end>\d+)$")


class RegionSet:
    """
    An ordered set of genomic intervals, with BED coordinates: 0-based, half-open
    ``[start, end)``.

    Order is kept as given, so position ``i`` in a ``RegionSet`` can be the same as
    position ``i`` in ``adata.var``. Chromosome names are compared as exact strings
    (``"chr1"`` and ``"1"`` do not match). Strand is not tracked.

    Parameters
    ----------
    chrom, start, end
        Equal-length sequences. ``end`` must be greater than ``start``.
    names
        Optional region names.
    """

    def __init__(self, chrom, start, end, names=None):
        self.chrom = np.asarray(chrom, dtype=str)
        self.start = np.asarray(start, dtype=np.int64)
        self.end = np.asarray(end, dtype=np.int64)
        if not (self.chrom.ndim == self.start.ndim == self.end.ndim == 1):
            raise ValueError("chrom, start and end must be 1-dimensional")
        if not (len(self.chrom) == len(self.start) == len(self.end)):
            raise ValueError("chrom, start and end must have the same length")
        if (self.start < 0).any() or (self.end <= self.start).any():
            raise ValueError("regions need 0 <= start < end")
        if names is not None:
            names = np.asarray(names, dtype=str)
            if names.shape != self.chrom.shape:
                raise ValueError("names must have one entry per region")
        self.names = names

    def __len__(self):
        return len(self.chrom)

    def __repr__(self):
        return f"RegionSet with {len(self)} regions"

    # ---- constructors / export -------------------------------------------------

    @classmethod
    def from_bed(cls, file):
        """Read a BED file: columns ``chrom start end [name]``, tab-separated, no header."""
        df = pd.read_csv(file, sep="\t", header=None, comment="#", dtype={0: str})
        if df.shape[1] < 3:
            raise ValueError("BED file needs at least 3 columns")
        names = df[3].astype(str) if df.shape[1] > 3 else None
        return cls(df[0], df[1], df[2], names=names)

    @classmethod
    def from_var_names(cls, names):
        """
        Parse feature names of the form ``chr1:100-200`` or ``chr1_100_200`` (the
        format ``epi.ct`` builds) as BED coordinates. The names are not
        changed; they are kept as ``names``.
        """
        chrom, start, end = [], [], []
        for n in names:
            m = _VAR_NAME.match(str(n))
            if m is None:
                raise ValueError(f"cannot parse region name {n!r}; expected 'chr:start-end' or 'chr_start_end'")
            chrom.append(m["chrom"])
            start.append(int(m["start"]))
            end.append(int(m["end"]))
        return cls(chrom, start, end, names=list(names))

    @classmethod
    def from_points(cls, chrom, pos, one_based):
        """
        Length-1 regions, for example CpG sites. ``one_based`` is required: a 1-based
        position ``p`` becomes ``[p-1, p)``, a 0-based one ``[p, p+1)``.
        """
        pos = np.asarray(pos, dtype=np.int64)
        start = pos - 1 if one_based else pos
        return cls(chrom, start, start + 1)

    def to_var_names(self):
        """Names as ``chrom:start-end`` strings."""
        return [f"{c}:{s}-{e}" for c, s, e in zip(self.chrom, self.start, self.end)]

    def to_dataframe(self):
        df = pd.DataFrame({"chrom": self.chrom, "start": self.start, "end": self.end})
        if self.names is not None:
            df["name"] = self.names
        return df

    # ---- operations ------------------------------------------------------------

    def extend(self, n):
        """Move both ends outwards by ``n`` bases (start is clipped at 0)."""
        if n < 0:
            raise ValueError("n must be >= 0")
        return RegionSet(self.chrom, np.maximum(self.start - n, 0), self.end + n, names=self.names)

    def overlap(self, other):
        """
        All overlapping pairs between ``self`` and ``other``.

        Returns ``(i, j)``: int arrays, where ``self[i[k]]`` overlaps ``other[j[k]]``.
        Pairs are sorted by ``i``, then ``j``. Intervals that only touch
        (``end == start``) do not overlap.
        """
        i_parts, j_parts = [], []
        for c in np.unique(self.chrom):
            qi = np.flatnonzero(self.chrom == c)
            si = np.flatnonzero(other.chrom == c)
            if len(si) == 0:
                continue
            si = si[np.argsort(other.start[si], kind="stable")]
            s_start, s_end = other.start[si], other.end[si]
            # Subjects before `lo` all end at or before the query start; subjects from
            # `hi` on all start at or after the query end. Filter what is between.
            max_end = np.maximum.accumulate(s_end)
            lo = np.searchsorted(max_end, self.start[qi], side="right")
            hi = np.searchsorted(s_start, self.end[qi], side="left")
            counts = np.maximum(hi - lo, 0)
            if counts.sum() == 0:
                continue
            q = np.repeat(np.arange(len(qi)), counts)
            offsets = np.arange(counts.sum()) - np.repeat(np.cumsum(counts) - counts, counts)
            s = lo[q] + offsets
            keep = s_end[s] > self.start[qi][q]
            i_parts.append(qi[q[keep]])
            j_parts.append(si[s[keep]])
        if not i_parts:
            return np.empty(0, dtype=np.int64), np.empty(0, dtype=np.int64)
        i, j = np.concatenate(i_parts), np.concatenate(j_parts)
        order = np.lexsort((j, i))
        return i[order], j[order]

    def intersect(self, other):
        """
        The overlapping part of every overlapping pair, as a new ``RegionSet`` (one
        region per pair, in the order of :meth:`overlap`).
        """
        i, j = self.overlap(other)
        return RegionSet(
            self.chrom[i],
            np.maximum(self.start[i], other.start[j]),
            np.minimum(self.end[i], other.end[j]),
        )
