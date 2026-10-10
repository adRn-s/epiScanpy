import warnings

import numpy as np
import pytest

from episcanpy import RegionSet, count_features
from episcanpy.count_matrix._bld_atac_mtx import peak_mtx

# (chrom, start, end, barcode); BED coordinates, peaks are [start, end)
PEAKS = [("chr1", 100, 200), ("chr1", 250, 350), ("chr1", 500, 600), ("chr2", 0, 50)]
FRAGMENTS = [
    ("chr1", 100, 200, "AA"),   # both ends in peak 1 (end 200 is outside [100, 200))
    ("chr1", 250, 320, "BB"),   # both ends in peak 2
    ("chr1", 150, 400, "CC"),   # start in peak 1; spans peak 2; end in no peak
    ("chr1", 250, 500, "DD"),   # start = peak 2 start, end = peak 3 start; touches peak 3
    ("chr1", 450, 650, "EE"),   # straddles peak 3, no end inside a peak
    ("chr1", 120, 130, "AA"),   # second fragment of AA in peak 1
    ("chr2", 10, 20, "FF"),     # chr2 peak
    ("chr3", 10, 20, "FF"),     # chromosome with no peaks
]


@pytest.fixture
def files(tmp_path):
    peaks = tmp_path / "peaks.bed"
    peaks.write_text("".join(f"{c}\t{s}\t{e}\n" for c, s, e in PEAKS))
    frags = tmp_path / "frags.tsv"
    frags.write_text("# comment\n" + "".join(f"{c}\t{s}\t{e}\t{b}\t1\n" for c, s, e, b in FRAGMENTS))
    return str(frags), str(peaks)


def _dense(adata):
    return adata.X.toarray()


@pytest.mark.parametrize("mode, legacy_mode", [("overlap", "overlap"), ("insertion", "transposition")])
def test_matches_legacy_peak_mtx(files, mode, legacy_mode):
    frags, peaks = files
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        old = peak_mtx(frags, peaks, mode=legacy_mode, n_jobs=1)
    new = count_features(frags, RegionSet.from_bed(peaks), mode=mode)

    rows = sorted(old.obs_names)
    assert list(new.obs_names) == rows
    old_cols = [old.var_names.get_loc(f"{c}_{s}_{e}") for c, s, e in PEAKS]
    np.testing.assert_array_equal(_dense(old[rows, :])[:, old_cols], _dense(new))


def test_hand_computed_counts(files):
    frags, peaks = files
    regions = RegionSet.from_bed(peaks)
    overlap = count_features(frags, regions, mode="overlap")
    #                 p1  p2  p3  chr2
    assert _dense(overlap).tolist() == [
        [2, 0, 0, 0],  # AA: both fragments overlap peak 1
        [0, 1, 0, 0],  # BB
        [1, 1, 0, 0],  # CC
        [0, 1, 0, 0],  # DD: touches peak 3 at 500, no overlap
        [0, 0, 1, 0],  # EE
        [0, 0, 0, 1],  # FF: chr3 fragment matches nothing
    ]
    insertion = count_features(frags, regions, mode="insertion")
    assert _dense(insertion).tolist() == [
        [3, 0, 0, 0],  # AA: starts 100, 120 and end 130 in peak 1; end 200 is not
        [0, 2, 0, 0],  # BB: both ends in peak 2
        [1, 0, 0, 0],  # CC: start only
        [0, 1, 1, 0],  # DD: start 250 in peak 2, end 500 in peak 3
        [0, 0, 0, 0],  # EE
        [0, 0, 0, 2],  # FF: both ends of the chr2 fragment
    ]
    assert list(overlap.obs_names) == ["AA", "BB", "CC", "DD", "EE", "FF"]
    assert list(overlap.var_names) == ["chr1:100-200", "chr1:250-350", "chr1:500-600", "chr2:0-50"]


def test_barcodes_argument_sets_obs_and_keeps_empty_cells(files):
    frags, peaks = files
    out = count_features(frags, RegionSet.from_bed(peaks), barcodes=["CC", "ZZ", "AA"])
    assert list(out.obs_names) == ["CC", "ZZ", "AA"]
    assert _dense(out).tolist() == [[1, 1, 0, 0], [0, 0, 0, 0], [2, 0, 0, 0]]


def test_region_order_and_names_are_kept(files):
    frags, _ = files
    regions = RegionSet(["chr1", "chr1"], [250, 100], [350, 200], names=["second", "first"])
    out = count_features(frags, regions)
    assert list(out.var_names) == ["second", "first"]
    assert _dense(out)[out.obs_names.get_loc("BB")].tolist() == [1, 0]


def test_no_overlap_and_bad_mode(files):
    frags, _ = files
    nothing = RegionSet(["chrX"], [0], [10])
    for mode in ("overlap", "insertion"):
        assert _dense(count_features(frags, nothing, mode=mode)).sum() == 0
    with pytest.raises(ValueError):
        count_features(frags, nothing, mode="transposition")
