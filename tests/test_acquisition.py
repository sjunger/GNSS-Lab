"""Tests of the acquisition (stage 1) with synthetic signals."""

import numpy as np
import pytest

from gnsslab.acquisition import AcqParams, acquire, refine
from gnsslab.constants import CODE_LEN, F_L1
from gnsslab.signalgen import SatSignal, Scenario, generate, quantize_int8, random_scenario

FS = 4e6
N = 4000


def _signal(sz, ms):
    x = quantize_int8(generate(sz, N * ms))
    return x - x.mean()


def _dcp(a, b):
    """Smallest difference of two code phases (cyclic)."""
    return (a - b + CODE_LEN / 2) % CODE_LEN - CODE_LEN / 2


@pytest.mark.parametrize("ppm", [0.0, 1.5, -2.0])
def test_finds_all_satellites_with_tcxo(ppm):
    sz = random_scenario(8, ppm=ppm, seed=11, cn0_range=(40, 50))
    res = acquire(_signal(sz, 20), AcqParams())
    found = {k.prn for k in res.found()}
    truth = {s.prn for s in sz.sats}
    assert found == truth
    for s in sz.sats:
        k = res.channel(s.prn)
        assert abs(k.doppler - sz.measured_doppler(s)) < 125      # half a step
        assert abs(_dcp(k.code_phase_chips, s.code_phase)) < 0.25
    assert res.offset_reliable
    # median of the satellite Dopplers: offset accurate to ±2.5 kHz
    assert abs(res.offset_hz - sz.offset_hz()) < 2500


def test_wide_search_range_without_tcxo():
    """Without TCXO (±20 ppm ≈ ±31.5 kHz) with a ±40 kHz search range."""
    sz = random_scenario(6, ppm=-18.0, seed=4, cn0_range=(42, 48))
    res = acquire(_signal(sz, 20), AcqParams(doppler_max=40000, max_ppm=25))
    assert {k.prn for k in res.found()} == {s.prn for s in sz.sats}
    assert res.offset_ppm == pytest.approx(-18.0, abs=1.5)
    assert not res.notes


def test_noise_only_no_false_alarms():
    sz = Scenario(fs=FS, seed=3, sats=[])
    for seed in range(3):
        sz.seed = seed
        res = acquire(_signal(sz, 20), AcqParams())
        assert res.found() == []
        assert res.offset_hz is None


def test_cn0_estimate():
    sz = Scenario(fs=FS, seed=8, sats=[SatSignal(prn=12, doppler=2000, code_phase=100.3, cn0=45)])
    res = acquire(_signal(sz, 20), AcqParams(prns=[12]))
    assert res.channel(12).cn0_dbhz == pytest.approx(45, abs=2.5)


def test_code_doppler_correction_with_long_integration():
    """Large offset + 100 ms: without correction the peak smears by ~2 samples."""
    sz = Scenario(fs=FS, ppm=-20, seed=1, sats=[SatSignal(prn=5, doppler=3000,
                                                          code_phase=300.4, cn0=36)])
    x = _signal(sz, 100)
    with_corr = acquire(x, AcqParams(ms=100, doppler_max=40000, prns=[5])).channel(5)
    without = acquire(x, AcqParams(ms=100, doppler_max=40000, prns=[5],
                                   code_doppler=False)).channel(5)
    assert with_corr.ratio > 1.3 * without.ratio
    assert abs(_dcp(with_corr.code_phase_chips, 300.4)) < 0.2


def test_weak_signal_only_with_refinement():
    sats = [SatSignal(prn=p, doppler=d, code_phase=cp, cn0=46)
            for p, d, cp in [(2, -3000, 100), (9, 1200, 400), (17, 3500, 800), (23, -500, 50)]]
    sats.append(SatSignal(prn=30, doppler=2500, code_phase=600.0, cn0=30))
    sz = Scenario(fs=FS, ppm=0.5, seed=21, sats=sats)
    x = _signal(sz, 400)
    res = acquire(x, AcqParams())
    assert not res.channel(30).ok
    new = refine(res, x, 400)
    assert new == [30]
    k = res.channel(30)
    assert k.ok and k.refined
    assert abs(_dcp(k.code_phase_chips, 600.0)) < 0.25
    assert {k.prn for k in res.found()} == {2, 9, 17, 23, 30}


def test_plausibility_implausible_doppler():
    """A 'satellite' far from the common offset is marked implausible."""
    sats = [SatSignal(prn=p, doppler=d, code_phase=cp, cn0=46)
            for p, d, cp in [(1, -2000, 10), (4, 1000, 200), (8, 2500, 500), (15, -500, 700)]]
    sats.append(SatSignal(prn=20, doppler=9000, code_phase=900, cn0=46))  # unrealistic
    sz = Scenario(fs=FS, ppm=0, seed=5, sats=sats)
    res = acquire(_signal(sz, 20), AcqParams())
    assert res.channel(20).detected and not res.channel(20).plausible
    assert {k.prn for k in res.found()} == {1, 4, 8, 15}


def test_note_for_too_large_ppm():
    sz = random_scenario(5, ppm=-12.0, seed=9, cn0_range=(44, 48))
    res = acquire(_signal(sz, 20), AcqParams(doppler_max=30000))
    assert any("ppm" in h for h in res.notes)


def test_other_sample_rate():
    fs = 2.5e6
    sz = Scenario(fs=fs, ppm=1, seed=2, sats=[SatSignal(prn=7, doppler=-1800, code_phase=512.7,
                                                        cn0=46)])
    x = quantize_int8(generate(sz, 2500 * 20))
    res = acquire(x - x.mean(), AcqParams(fs=fs, prns=[6, 7, 8]))
    k = res.channel(7)
    assert k.ok and abs(_dcp(k.code_phase_chips, 512.7)) < 0.4
    assert abs(k.doppler - sz.measured_doppler(sz.sats[0])) < 125


def test_json_export():
    sz = random_scenario(4, seed=1, cn0_range=(45, 48))
    res = acquire(_signal(sz, 10), AcqParams(ms=10))
    d = res.as_dict()
    assert sorted(d["found"]) == sorted(s.prn for s in sz.sats)
    assert len(d["channels"]) == 32
    import json
    json.dumps(d)   # must be serialisable


@pytest.mark.parametrize("ms,doppler_max", [(20, 40000), (100, 10000)])
def test_significance_no_false_alarms_with_noise(ms, doppler_max):
    for seed in (10, 11):
        sz = Scenario(fs=FS, seed=seed, sats=[])
        res = acquire(_signal(sz, ms), AcqParams(ms=ms, doppler_max=doppler_max))
        assert res.found() == []
        assert max(k.significance for k in res.channels) < 9.5


def test_weak_satellite_via_significance():
    """31 dB-Hz: peak/side peak stays < 2, but the significance suffices at 400 ms."""
    sz = Scenario(fs=FS, ppm=1, seed=6, sats=[SatSignal(prn=13, doppler=1500, code_phase=940.0,
                                                        cn0=31)])
    res = acquire(_signal(sz, 400), AcqParams(ms=400, doppler_max=6000, prns=[13, 14]))
    k = res.channel(13)
    assert k.ratio < 2.5 and k.significance > 12 and k.ok
    assert abs(_dcp(k.code_phase_chips, 940.0)) < 0.25
    assert not res.channel(14).detected


def test_staged_search(tmp_path):
    """Weak satellites: 20 ms are not enough, the staged search takes 200 ms."""
    from gnsslab.acquisition import AcqParams, acquire, staged_search
    from gnsslab.iq import read_iq
    from gnsslab.signalgen import SatSignal, Scenario, generate_file
    path = str(tmp_path / "weak.bin")
    sz = Scenario(fs=4e6, ppm=0.6, seed=12, sats=[
        SatSignal(prn=p, doppler=d, code_phase=c, cn0=31.0)
        for p, d, c in ((3, 1500, 100), (9, -2200, 400), (17, 800, 900), (25, -300, 222))])
    generate_file(path, sz, 0.55)
    par = AcqParams(fs=4e6)
    short = acquire(read_iq(path, "int8", 400000, 80000, remove_dc=True), par)
    assert len(short.found()) < 4
    messages = []
    res, _ = staged_search(path, "int8", par, refine_ms=0, report=messages.append)
    assert sorted(k.prn for k in res.found()) == [3, 9, 17, 25]
    assert res.params.ms == 200 and messages
