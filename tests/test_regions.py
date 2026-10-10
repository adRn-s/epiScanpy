import numpy as np
import pytest

import episcanpy as epi
from episcanpy import RegionSet


def _brute(a, b):
    pairs = [
        (i, j)
        for i in range(len(a))
        for j in range(len(b))
        if a.chrom[i] == b.chrom[j] and a.start[i] < b.end[j] and b.start[j] < a.end[i]
    ]
    return sorted(pairs)


def test_overlap_matches_brute_force_on_random_intervals():
    # long intervals nest inside each other and span several others: this is
    # where a plain "sort by start, search" scheme drops pairs
    rng = np.random.default_rng(0)

    def rand_set(n):
        chrom = rng.choice(["chr1", "chr2", "chrX"], n)
        start = rng.integers(0, 500, n)
        return RegionSet(chrom, start, start + rng.integers(1, 200, n))

    for _ in range(20):
        a, b = rand_set(60), rand_set(80)
        i, j = a.overlap(b)
        assert list(zip(i.tolist(), j.tolist())) == _brute(a, b)


def test_touching_intervals_do_not_overlap():
    a = RegionSet(["chr1"], [100], [200])
    b = RegionSet(["chr1", "chr1"], [200, 0], [300, 100])
    i, j = a.overlap(b)
    assert len(i) == 0 and len(j) == 0


def test_chromosome_names_are_exact():
    a = RegionSet(["chr1"], [0], [10])
    assert len(a.overlap(RegionSet(["1"], [0], [10]))[0]) == 0


def test_intersect_returns_shared_part():
    a = RegionSet(["chr1"], [100], [200])
    b = RegionSet(["chr1", "chr1"], [150, 0], [400, 120])
    out = a.intersect(b)
    assert out.to_dataframe()[["start", "end"]].values.tolist() == [[150, 200], [100, 120]]  # pair order: by index in `b`


def test_extend_clips_at_zero_and_enables_promoter_overlap():
    peaks = RegionSet(["chr1"], [1000], [1500])
    tss = RegionSet(["chr1"], [500], [501])
    assert len(peaks.overlap(tss)[0]) == 0
    assert len(peaks.extend(600).overlap(tss)[0]) == 1
    assert peaks.extend(5000).start[0] == 0


def test_cpg_sites_to_regions_respects_coordinate_base():
    regions = RegionSet(["chr1"], [100], [200])  # covers 1-based positions 101..200
    pos = [100, 101, 200, 201]  # 1-based: only 101, 200 hit; 0-based: only 100, 101 hit
    one = regions.overlap(RegionSet.from_points(["chr1"] * 4, pos, one_based=True))[1]
    zero = regions.overlap(RegionSet.from_points(["chr1"] * 4, pos, one_based=False))[1]
    assert one.tolist() == [1, 2]
    assert zero.tolist() == [0, 1]  # 0-based 200 is outside [100, 200)
    with pytest.raises(TypeError):
        RegionSet.from_points(["chr1"], [1])


def test_bed_roundtrip_and_var_names(tmp_path):
    bed = tmp_path / "r.bed"
    bed.write_text("chr1\t10\t20\tpeakA\nchr2\t5\t9\tpeakB\n")
    rs = RegionSet.from_bed(bed)
    assert rs.names.tolist() == ["peakA", "peakB"]
    assert rs.to_var_names() == ["chr1:10-20", "chr2:5-9"]
    assert RegionSet.from_var_names(["chr1_10_20", "chr2:5-9"]).end.tolist() == [20, 9]
    with pytest.raises(ValueError):
        RegionSet.from_var_names(["GAPDH"])


@pytest.mark.parametrize("args", [
    ([ "chr1"], [5], [5]),
    (["chr1"], [-1], [5]),
    (["chr1", "chr1"], [1], [5, 6]),
])
def test_invalid_regions_rejected(args):
    with pytest.raises(ValueError):
        RegionSet(*args)


def test_exported_at_top_level():
    assert epi.RegionSet is RegionSet
