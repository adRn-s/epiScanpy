import warnings

import numpy as np
import pandas as pd
import pytest

from episcanpy import FragmentSet, RegionSet, count_features
from episcanpy.count_matrix._bld_atac_mtx import peak_mtx

# (chrom, start, end, barcode); BED coordinates, peaks are [start, end)
PEAKS = [("chr1", 100, 200), ("chr1", 250, 350), ("chr1", 500, 600), ("chr2", 0, 50)]
FRAGMENTS = [
    ("chr1", 100, 200, "AA"),
    ("chr1", 250, 320, "BB"),
    ("chr1", 150, 400, "CC"),
    ("chr1", 250, 500, "DD"),
    ("chr1", 450, 650, "EE"),
    ("chr1", 120, 130, "AA"),
    ("chr2", 10, 20, "FF"),
    ("chr3", 10, 20, "FF"),
]


@pytest.fixture
def files(tmp_path):
    peaks = tmp_path / "peaks.bed"
    peaks.write_text("".join(f"{c}\t{s}\t{e}\n" for c, s, e in PEAKS))
    frags = tmp_path / "frags.tsv"
    frags.write_text("# comment\n" + "".join(f"{c}\t{s}\t{e}\t{b}\t1\n" for c, s, e, b in FRAGMENTS))
    return str(frags), str(peaks)


def test_from_fragments(files):
    frags, _ = files
    fset = FragmentSet.from_fragments(frags)
    assert len(fset) == 8
    assert set(fset.barcodes) == {"AA", "BB", "CC", "DD", "EE", "FF"}
    assert set(fset.chrom) == {"chr1", "chr2", "chr3"}


@pytest.mark.parametrize("mode", ["overlap", "insertion"])
def test_count_matches_count_features(files, mode):
    frags, peaks = files
    fset = FragmentSet.from_fragments(frags)
    new = fset.count(RegionSet.from_bed(peaks), mode=mode)
    old = count_features(frags, RegionSet.from_bed(peaks), mode=mode)
    assert list(new.obs_names) == list(old.obs_names)
    np.testing.assert_array_equal(new.X.toarray(), old.X.toarray())
    assert (new.X.dtype == old.X.dtype == np.int64)


def test_matches_legacy_peak_mtx(files):
    frags, peaks = files
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        old = peak_mtx(frags, peaks, mode="transposition", n_jobs=1)
    new = FragmentSet.from_fragments(frags).count(RegionSet.from_bed(peaks), mode="insertion")

    rows = sorted(old.obs_names)
    old_cols = [old.var_names.get_loc(f"{c}_{s}_{e}") for c, s, e in PEAKS]
    np.testing.assert_array_equal(old[rows, :].X.toarray()[:, old_cols], new.X.toarray())


def test_count_in_memory():
    fset = FragmentSet(["chr1", "chr1"], [100, 250], [200, 350], barcodes=["A", "B"])
    regions = RegionSet(["chr1"], [100], [250])
    adata = fset.count(regions)
    assert adata.shape == (2, 1)
    np.testing.assert_array_equal(adata.X.toarray(), np.array([[1], [0]], dtype=np.int64))
    assert list(adata.obs_names) == ["A", "B"]


def test_count_barcode_order():
    fset = FragmentSet(["chr1", "chr1"], [100, 250], [200, 350], barcodes=["B", "A"])
    adata = fset.count(RegionSet(["chr1"], [100], [250]), barcodes=["A", "B", "C"])
    assert list(adata.obs_names) == ["A", "B", "C"]
    np.testing.assert_array_equal(adata.X.toarray(), np.array([[1], [0], [0]], dtype=np.int64))


def test_to_dataframe(files):
    frags, _ = files
    fset = FragmentSet.from_fragments(frags)
    df = fset.to_dataframe()
    assert list(df.columns) == ["chrom", "start", "end", "barcode"]
    assert len(df) == 8
    assert set(df["barcode"]) == {"AA", "BB", "CC", "DD", "EE", "FF"}
    pd.testing.assert_frame_equal(df, fset.to_dataframe())


@pytest.mark.parametrize(
    "args, kwargs",
    [
        ((["chr1", "chr1"], [100, 250], [200]), {}),          # end too short
        ((["chr1"], [100], [200], ["A", "B"]), {}),           # barcodes too long
        ((["chr1"], [-1], [200]), {}),                        # negative start
        ((["chr1"], [200], [200]), {}),                       # end == start
        ((["chr1"], [250], [200]), {}),                       # end < start
    ],
)
def test_invalid_ctor(args, kwargs):
    with pytest.raises(ValueError):
        FragmentSet(*args, **kwargs)
