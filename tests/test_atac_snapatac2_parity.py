"""Parity check between epiScanpy ATAC counting and SnapATAC2.

Gate for retiring `ct.peak_mtx` / `ct.window_mtx` in favour of SnapATAC2.

Verified on a 5-fragment / 3-peak fixture (see `FRAGMENTS` below):

- epi ``mode="overlap"`` == SnapATAC2 ``counting_strategy="fragment"``.
- epi ``mode="transposition"`` == **no** SnapATAC2 counting strategy.
  epiScanpy counts an insertion for each fragment end that lands in a feature,
  so a fragment straddling a peak contributes 0 while one ending just past its
  right edge contributes 1; SnapATAC2 `insertion` / `paired-insertion` count
  fragment ends strictly inside the region, `fragment` counts fragments
  overlapping it. Different semantics, not a bug in either tool.
- ``window_mtx`` == **no** SnapATAC2 tile strategy, for the same reason.

So `peak_mtx` can only be retired in favour of `snapatac2.pp.make_peak_matrix`
for the `overlap`/`fragment` case; `transposition` (epi's default) has no
SnapATAC2 equivalent and must not be presented as interchangeable.

The tests below assert the documented parity and the documented non-parity, so a
future SnapATAC2 release that changes counting semantics trips them and forces a
re-audit before anything is deleted.

Skipped when snapatac2 is not installed (SnapATAC2 is a core scverse package,
planned hard dependency, but not in `install_requires` yet).

Everything is synthetic and deterministic; no network, no downloaded datasets.
"""
import warnings

import numpy as np
import pytest

snap = pytest.importorskip("snapatac2")

from episcanpy.count_matrix._bld_atac_mtx import peak_mtx, window_mtx

# One small chromosome keeps `window_mtx` cheap: it builds windows for a whole
# genome, so `make_windows` is monkeypatched below.
CHROM = "chr1"
CHROM_SIZE = 2000  # > 2x window_size so both tiles are complete 500bp bins

PEAKS = [
    (CHROM, 100, 200),
    (CHROM, 250, 350),
    (CHROM, 500, 600),
]

# (chrom, start, stop, barcode). epiScanpy reads column 4, SnapATAC2 needs column 5.
FRAGMENTS = [
    (CHROM, 100, 200, "AA"),   # both ends inside peak 1
    (CHROM, 250, 320, "BB"),   # overlaps peak 1; end 320 is in no peak
    (CHROM, 150, 400, "CC"),   # end 150 in peak 1, end 400 in no peak
    (CHROM, 250, 500, "DD"),   # ends at peak starts: 250 = peak 2 start, 500 = peak 3 start
    (CHROM, 450, 650, "EE"),   # straddles peak 3, no end inside a peak
]

TILE_NAMES = ["chr1_1_500", "chr1_501_1000"]


def _write_fixture(tmp_path, monkeypatch):
    peaks = tmp_path / "peaks.bed"
    peaks.write_text("".join(f"{c}\t{s}\t{e}\n" for c, s, e in PEAKS))

    frags = tmp_path / "fragments.tsv"
    frags.write_text("".join(f"{c}\t{s}\t{e}\t{b}\t1\n" for c, s, e, b in FRAGMENTS))

    # window_mtx calls make_windows(window_size, chromosomes='human'); the built-in
    # tables are whole genomes and too big for a test fixture.
    windows = {"1": [[1, 500, TILE_NAMES[0]], [501, 1000, TILE_NAMES[1]]]}
    monkeypatch.setattr("episcanpy.count_matrix._bld_atac_mtx.make_windows", lambda *a, **k: windows)
    return peaks, frags


def _snap_matrix(frags, tmp_path, peaks=None, strategy="paired-insertion", bin_size=None):
    data = snap.pp.import_fragments(
        frags,
        chrom_sizes={CHROM: CHROM_SIZE},
        file=tmp_path / f"imported_{strategy}.h5ad",
        min_num_fragments=0,
        sorted_by_barcode=False,
    )
    if peaks is not None:
        out = snap.pp.make_peak_matrix(data, peak_file=peaks, counting_strategy=strategy, inplace=False)
    else:
        snap.pp.add_tile_matrix(data, bin_size=bin_size, exclude_chroms=None, counting_strategy=strategy)
        out = data
    return out.to_memory() if hasattr(out, "to_memory") else out


def _epi_matrix(frags, peaks, mode):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return peak_mtx(str(frags), str(peaks), mode=mode, n_jobs=1)


def _aligned(epi, snp, tile_names=None):
    """Return (epi, snap) count matrices in the same barcode and feature order.

    SnapATAC2 names features ``chr1:100-200`` (peaks) or ``chr1:0-500`` (tiles),
    epiScanpy names them ``chr1_100_200`` / ``chr1_1_500``; strip the punctuation
    to line them up. `tile_names` maps epi tile names to SnapATAC2 tile names,
    which are 0-based and split on the chromosome size rather than window_size.
    """
    cols = {n.replace(":", "_").replace("-", "_"): i for i, n in enumerate(snp.var_names)}
    order = [cols[v] for v in (tile_names or epi.var_names)]
    rows = sorted(epi.obs_names)
    Xepi = np.asarray(epi[rows, :].X.todense())
    Xsnp = np.asarray(snp[rows, :].X.todense())[:, order]
    return Xepi, Xsnp


def _matching(epi, frags, tmp_path, tiles=None, peaks=None, bin_size=None):
    """SnapATAC2 counting strategies whose counts equal `epi`'s, for this fixture."""
    return {
        s: _aligned(epi, _snap_matrix(frags, tmp_path, peaks=peaks, bin_size=bin_size, strategy=s), tiles)[1]
        for s in ("insertion", "paired-insertion", "fragment")
    }


def test_peak_mtx_overlap_matches_fragment_strategy(tmp_path, monkeypatch):
    peaks, frags = _write_fixture(tmp_path, monkeypatch)
    epi = _epi_matrix(frags, peaks, mode="overlap")
    Xepi, Xsnp = _aligned(epi, _snap_matrix(frags, tmp_path, peaks=peaks, strategy="fragment"))
    np.testing.assert_array_equal(Xepi, Xsnp)


def test_peak_mtx_transposition_has_no_snap_equivalent(tmp_path, monkeypatch):
    """Documented non-parity: `transposition` is epiScanpy-only.

    Remove this test only if a SnapATAC2 `counting_strategy` starts matching it
    (then retire `peak_mtx` and pin the mapping instead).
    """
    peaks, frags = _write_fixture(tmp_path, monkeypatch)
    epi = _epi_matrix(frags, peaks, mode="transposition")
    Xepi, _ = _aligned(epi, _snap_matrix(frags, tmp_path, peaks=peaks, strategy="fragment"))

    matches = _matching(epi, frags, tmp_path, peaks=peaks)
    hits = [s for s, X in matches.items() if np.array_equal(Xepi, X)]
    assert not hits, (
        f"epi 'transposition' now matches SnapATAC2 {hits}; re-audit and retire "
        f"peak_mtx if the parity holds across fixtures."
    )


def test_window_mtx_has_no_snap_equivalent(tmp_path, monkeypatch):
    """Documented non-parity: `window_mtx` is epiScanpy-only. See above."""
    _, frags = _write_fixture(tmp_path, monkeypatch)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        epi = window_mtx(str(frags), valid_bcs=None, window_size=500, species="human", n_jobs=1)

    # SnapATAC2 tiles are 0-based and split on chrom_size; map them to epi windows.
    tiles = ["chr1_0_500", "chr1_500_1000"]
    matches = _matching(epi, frags, tmp_path, tiles=tiles, bin_size=500)
    hits = [s for s, X in matches.items() if np.array_equal(_aligned(epi, _snap_matrix(frags, tmp_path, bin_size=500, strategy="fragment"), tiles)[0], X)]
    assert not hits, (
        f"window_mtx now matches SnapATAC2 {hits}; re-audit and retire window_mtx "
        f"if the parity holds across fixtures."
    )
