"""Dropped samples: found from the code phase jumps, whole ms from the bit edges."""

import numpy as np
import pytest

from gnsslab import gaps, glonass, signalgen as sg
from gnsslab.iq import read_iq, write_iq
from gnsslab.wideband import GapFiller


def _recording(path, cut_s, missing, dur=14.0, sz=None):
    sz = sz or sg.random_scenario(6, cn0_range=(40, 46), seed=3)
    n = int(dur * sz.fs)
    gen = sg.Generator(sz, n)
    cut = int(cut_s * sz.fs)
    pos = 0
    while pos < n:
        m = min(1 << 20, n - pos)
        x = gen.block(pos, m)
        keep = np.ones(m, bool)
        a, b = max(cut, pos), min(cut + missing, pos + m)
        if b > a:
            keep[a - pos:b - pos] = False
        write_iq(path, x[keep], "int8", append=pos > 0)
        pos += m
    return cut


@pytest.mark.parametrize("missing", [3062, 37680])
def test_gap_found_with_whole_ms(tmp_path, missing):
    p = str(tmp_path / "g.bin")
    cut = _recording(p, 6.3, missing)
    r = gaps.find_gaps(p)
    assert len(r.gaps) == 1
    g = r.gaps[0]
    assert abs(g.sample - cut) <= 4000            # within 1 ms
    assert g.missing == pytest.approx(missing, abs=1.0)


def test_no_gap(tmp_path):
    p = str(tmp_path / "n.bin")
    _recording(p, 100.0, 0, dur=8.0)
    r = gaps.find_gaps(p)
    assert r.gaps == [] and r.checked and r.usable == r.probes


def test_gaps_with_weak_satellites(tmp_path):
    """31 to 33 dB-Hz: too weak for the short probes, found with the long ones –
    moment, size and whole ms (5.2 ms are missing)."""
    p = str(tmp_path / "w.bin")
    cut = _recording(p, 6.1, 20800, dur=12.0, sz=sg.random_scenario(5, cn0_range=(31, 33), seed=7))
    r = gaps.find_gaps(p)
    assert r.checked and len(r.gaps) == 1
    g = r.gaps[0]
    assert abs(g.sample - cut) <= 5 * 4000
    assert g.missing == pytest.approx(20800, abs=1.0) and g.whole_ms == 5


def test_weak_satellites_without_a_gap(tmp_path):
    p = str(tmp_path / "w0.bin")
    _recording(p, 100.0, 0, dur=10.0, sz=sg.random_scenario(5, cn0_range=(31, 33), seed=5))
    r = gaps.find_gaps(p)
    assert r.checked and r.gaps == []


def test_signals_too_weak_are_not_no_gap(tmp_path):
    """Too weak for the long probes too: no verdict (25 December 2026: 'no gaps
    found' without one usable probe)."""
    p = str(tmp_path / "x.bin")
    _recording(p, 4.0, 3062, dur=8.0, sz=sg.random_scenario(5, cn0_range=(24, 25), seed=3))
    r = gaps.find_gaps(p)
    assert not r.gaps and not r.checked
    assert r.notes


def test_agreed_code_phase():
    """All but one probe must agree; two old and two new values are no value."""
    a = gaps._agreed(np.array([3999.5, 0.5, 0.0, 700.0]), 4000, 1.5)
    assert gaps._wrap(a, 4000) == pytest.approx(0, abs=0.5)
    assert gaps._agreed(np.array([10.0, 10.0, 810.0, 810.0]), 4000, 1.5) is None
    assert gaps._agreed(np.array([10.0, np.nan, np.nan, 10.0]), 4000, 1.5) is None


def test_l1_must_be_in_the_middle(tmp_path):
    """A wideband recording (centre 1568.259 MHz) has no GPS signal at its centre."""
    with pytest.raises(ValueError, match="split"):
        gaps.find_gaps(str(tmp_path / "none.bin"), fs=20e6, fc=1568.259e6)


def test_gap_filler(tmp_path):
    p = str(tmp_path / "f.bin")
    x = (np.arange(100) % 50 - 25).astype(np.float32) + 0j
    write_iq(p, x, "int8")
    f = GapFiller(p, "int8", [(40, 7)])
    y = f.read(0, f.total)
    assert f.total == 107
    assert np.all(y[40:47] == 0)
    assert np.allclose(y[:40], read_iq(p, "int8", 0, 40))
    assert np.allclose(y[47:], read_iq(p, "int8", 40, 60))
    assert np.allclose(f.read(45, 10), y[45:55])


def _band(band):
    """Four satellites of a band of its own, weak and strong, at 10 MS/s."""
    if band == "l5":
        sats = [("l5", 1, 1500.0, 42), ("e5a", 21, -2100.0, 40), ("e5a", 26, 900.0, 43),
                ("b2a", 25, -700.0, 41)]
        fc = 1176.45e6
    elif band == "e5b":
        sats = [("e5b", 1, 1500.0, 44), ("e5b", 21, -2100.0, 43), ("b2b", 26, 900.0, 44),
                ("b2b", 25, -700.0, 44)]
        fc = 1207.14e6
    elif band == "l2c":
        sats = [("l2c", 5, 1500.0, 41), ("l2c", 7, -2100.0, 43), ("l2c", 12, 900.0, 42),
                ("l2c", 29, -700.0, 44)]
        return sg.Scenario(fs=4e6, ppm=0.3, seed=4, fc=1227.6e6, sats=[
            sg.SatSignal(prn=p, system=s, doppler=d, cn0=c, seed=i, code_phase=2300.3 * (i + 1))
            for i, (s, p, d, c) in enumerate(sats)])
    else:
        sats = [("glonass", 5, 2600.0, 40), ("glonass", 7, -800.0, 44),
                ("glonass", 8, -3400.0, 44), ("glonass", 12, 400.0, 42)]
        fc = glonass.F_CENTER
    return sg.Scenario(fs=10e6, ppm=0.3, seed=4, fc=fc, sats=[
        sg.SatSignal(prn=p, system=s, doppler=d, cn0=c, seed=i,
                     code_phase=(110.3 if band == "glonass" else 2300.3) * (i + 1))
        for i, (s, p, d, c) in enumerate(sats)])


@pytest.mark.parametrize("band, missing", [("l5", 90392), ("e5b", 90392),
                                           ("glonass", 58336)])
def test_gap_in_the_bands_of_their_own(tmp_path, band, missing):
    """The gaps of 17 December 2026: 9 ms on L5, 5.8 ms on GLONASS – more than
    one code period, so the whole ms come from the secondary codes or the meander."""
    p = str(tmp_path / "b.bin")
    sz = _band(band)
    cut = _recording(p, 2.6, missing, dur=5.2, sz=sz)
    r = gaps.find_gaps(p, fs=sz.fs, band=band, fc=sz.fc)
    assert len(r.prns) == 4 and len(r.gaps) == 1, (r.prns, r.gaps, r.notes)
    g = r.gaps[0]
    assert abs(g.sample - cut) <= 20000                       # within 2 ms
    assert g.missing == pytest.approx(missing, abs=4.0)
    assert g.whole_ms == missing // 10000 and g.bit_votes >= 2


def test_gap_on_l2c(tmp_path):
    """CM is 20 ms long: the moment is found to some 20 ms, the length modulo 20 ms."""
    p = str(tmp_path / "b.bin")
    sz = _band("l2c")
    cut = _recording(p, 2.6, 22000, dur=5.2, sz=sz)                # 5.5 ms
    r = gaps.find_gaps(p, fs=sz.fs, band="l2c", fc=sz.fc)
    assert len(r.prns) == 4 and len(r.gaps) == 1, (r.prns, r.gaps, r.notes)
    assert abs(r.gaps[0].sample - cut) <= 2 * 80000
    assert r.gaps[0].missing == pytest.approx(22000, abs=3.0)


def test_band_from_the_centre_frequency():
    assert gaps.band_of(1176.45e6) == "l5"
    assert gaps.band_of(1207.14e6) == "e5b"
    assert gaps.band_of(1227.6e6) == "l2c"
    assert gaps.band_of(1268.52e6) == "b3i"
    assert gaps.band_of(1245.78125e6) == "g2"
    assert gaps.band_of(1601.71875e6) == "glonass"
    assert gaps.band_of(1575.42e6) == gaps.band_of(None) == "gps"
    with pytest.raises(ValueError):
        gaps.find_gaps(__file__, band="l2")


def test_too_few_satellites_is_not_no_gap(tmp_path):
    p = str(tmp_path / "e.bin")
    _recording(p, 100.0, 0, dur=0.8, sz=sg.Scenario(seed=1))
    r = gaps.find_gaps(p)
    assert r.probes == 0 and "no gap search" in r.notes[0]


def test_common_code_drift_is_no_gap(tmp_path):
    """All satellites at a similar Doppler: their codes drift by the same amount
    between the first probes. It used to be reported as a gap at every probe; a
    gap near the end of the file made the search fail."""
    sz = sg.Scenario(fs=4e6, seed=7, sats=[
        sg.SatSignal(prn=p, doppler=4200.0 + 40 * i, cn0=45, code_phase=150.0 * i + 11, seed=i)
        for i, p in enumerate((3, 8, 14, 22, 27))])
    p = str(tmp_path / "d.bin")
    _recording(p, 100.0, 0, dur=6.0, sz=sz)
    assert gaps.find_gaps(p).gaps == []
    q = str(tmp_path / "e.bin")
    cut = _recording(q, 5.2, 4321, dur=6.0, sz=sz)       # 0.8 s before the end
    r = gaps.find_gaps(q)
    assert len(r.gaps) == 1 and abs(r.gaps[0].sample - cut) <= 4000
