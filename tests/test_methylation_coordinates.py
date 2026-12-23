import numpy as np

from episcanpy.count_matrix._bld_met_mtx import methylation_level
from episcanpy.count_matrix._features import load_features_bed, make_windows

# allc positions are 1-based. A feature covering bases 101..200 (1-based) is
# BED "chr1 100 200" and, in the 1-based closed convention of GTF/GFF and
# make_windows, [101, 200].
# Only cyt[0] (position), cyt[-2] (methylated reads), cyt[-1] (total reads) are read.
def _cyt(pos, meth):
    return [pos, "+", "CGN", meth, 10]


# neighbours at 100 and 201 are methylated; the three bases inside are not
CYTOSINES = {"1": [_cyt(100, 10), _cyt(101, 0), _cyt(150, 0), _cyt(200, 0), _cyt(201, 10)]}


def _level(features, cytosines=CYTOSINES):
    return methylation_level(cytosines, features, ["1"])


def test_bed_feature_excludes_the_base_before_its_start(tmp_path):
    bed = tmp_path / "f.bed"
    bed.write_text("chr1\t100\t200\tpeak\n")
    features = load_features_bed(str(bed), chromosomes=["1"])
    # old behaviour also counted position 100 (methylated) -> 10/(1+40) = 0.244
    assert _level(features) == ["0.000"]


def test_bed_and_one_based_closed_features_agree_on_the_same_bases(tmp_path):
    bed = tmp_path / "f.bed"
    bed.write_text("chr1\t100\t200\n")
    from_bed = load_features_bed(str(bed), chromosomes=["1"])
    one_based = {"1": [[101, 200, "peak"]]}  # what GTF/GFF/make_windows give
    assert _level(from_bed) == _level(one_based) == ["0.000"]


def test_one_base_bed_feature_is_that_base_only(tmp_path):
    bed = tmp_path / "one.bed"
    bed.write_text("chr1\t100\t101\n")  # the single base at 1-based position 101
    features = load_features_bed(str(bed), chromosomes=["1"])
    assert _level(features, {"1": [_cyt(101, 10)]}) == ["0.909"]  # 10 / (1 + 10)
    assert np.isnan(_level(features, {"1": [_cyt(100, 10)]})[0])
    assert np.isnan(_level(features, {"1": [_cyt(102, 10)]})[0])


def test_make_windows_stay_one_based_closed():
    windows = make_windows(100, chromosomes=["1"], chromosome_sizes=[1000])
    assert windows["1"][0][:2] == [1, 100]
    # cytosines at 1 and 100 are the first window's first and last base
    cyt = {"1": [_cyt(1, 10), _cyt(100, 10), _cyt(101, 0)]}
    assert _level(windows, cyt)[0] == format(20 / 21, ".3f")


def test_gtf_with_only_numeric_chromosomes_keeps_string_keys(tmp_path):
    from episcanpy.count_matrix._features import load_features_gtf

    gtf = tmp_path / "f.gtf"
    gtf.write_text(
        '1\tsrc\texon\t101\t200\t.\t+\t.\tgene_id "g"; transcript_id "t";\n'
        '2\tsrc\texon\t5\t50\t.\t+\t.\tgene_id "h"; transcript_id "u";\n'
    )
    assert sorted(load_features_gtf(str(gtf))) == ["1", "2"]  # were ints 1, 2; key order comes from a set
    only_one = load_features_gtf(str(gtf), chromosomes=["1"])  # was {}
    assert only_one == {"1": [[101, 200, "exon_src_0"]]}
    # the keys must work with the str chromosome names the methylation code uses
    assert _level(only_one) == ["0.000"]
