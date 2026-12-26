"""Tests of the tracking (stage 2) with synthetic signals."""

import numpy as np
import pytest

from gnsslab.signalgen import Generator, SatSignal, Scenario, generate_file
from gnsslab.tracking import (MODE_PLL, ChannelStart, TrackParams, bit_boundary_from_transitions,
                             load, save, track_all, track_channel)

FS = 4e6


def _file(tmp_path, sats, duration=4.0, ppm=1.5, seed=4):
    sz = Scenario(fs=FS, ppm=ppm, seed=seed, sats=sats)
    path = str(tmp_path / "t.bin")
    n = generate_file(path, sz, duration, meta=False)
    return path, Generator(sz, n)


def _start(g, i, df=0.0, dchips=0.0):
    """Start values as from the acquisition, with a deliberate error."""
    s = g.sz.sats[i]
    return ChannelStart(prn=s.prn, doppler=float(g.expected_doppler(i, 0)) + df,
                        code_start_sample=(s.code_phase + dchips) * FS / 1.023e6)


def _bits_from_track(tr, from_s):
    """20 ms sums from the bit boundary -> bit sequence (±1) and start indices."""
    ip = tr.data["ip"]
    k = np.arange(len(ip))
    i0 = np.nonzero((tr.t >= from_s) & ((k - tr.bit_boundary) % 20 == 0))[0][0]
    nb = (len(ip) - i0) // 20
    bits = np.sign(ip[i0:i0 + nb * 20].reshape(nb, 20).sum(axis=1))
    return bits, i0 + 20 * np.arange(nb)


@pytest.mark.parametrize("cn0", [45, 35, 31])
def test_tracks_code_carrier_bits(tmp_path, cn0):
    path, g = _file(tmp_path, [SatSignal(prn=7, doppler=2100, doppler_rate=0.8, code_phase=300.0,
                                         cn0=cn0, bit_offset_ms=7)])
    tr = track_channel(path, _start(g, 0, df=60, dchips=0.2), TrackParams())
    d = tr.data
    assert tr.status == "tracking"
    assert tr.bit_boundary == 13                    # 20 − 7 ms
    m = tr.t > 2.5
    # code phase: chip 0 arrives at the reported sample
    chips = g.expected_chips(0, d["sample"][m])
    err = (chips + 511.5) % 1023 - 511.5
    assert abs(err.mean()) < 0.03 and err.std() < 0.03
    # carrier frequency follows the Doppler including the Doppler rate
    df = d["f_carrier"][m] - g.expected_doppler(0, d["sample"][m])
    assert abs(df.mean()) < 0.5 and df.std() < 3
    # navigation bits without errors (apart from the 180° sign of the Costas loop)
    bits, idx = _bits_from_track(tr, 2.5)
    truth = g.expected_bit(0, d["sample"][idx] + 2000)
    hits = np.mean(bits == truth)
    assert max(hits, 1 - hits) == 1.0
    z = tr.summary()
    assert z["cn0_mean_dbhz"] == pytest.approx(cn0, abs=1.5)
    assert z["lock_fraction"] > (0.9 if cn0 >= 35 else 0.7)
    assert z["doppler_rate_hz_s"] == pytest.approx(0.8, abs=1.0 if cn0 < 40 else 0.2)


def test_lost_without_signal(tmp_path):
    path, g = _file(tmp_path, [SatSignal(prn=7, doppler=0, code_phase=100, cn0=45)], duration=4.0)
    # wrong satellite: PRN 8 is not in the signal
    tr = track_channel(path, ChannelStart(prn=8, doppler=g.expected_doppler(0, 0),
                                          code_start_sample=391.0), TrackParams())
    assert tr.status.startswith("lost")


def test_bit_boundary_histogram():
    h = np.full(20, 3.0)
    h[11] = 40
    assert bit_boundary_from_transitions(h) == 11
    assert bit_boundary_from_transitions(np.full(20, 5.0)) is None


def test_invalid_coherence_time(tmp_path):
    path, g = _file(tmp_path, [SatSignal(prn=1, cn0=45)], duration=0.1)
    with pytest.raises(ValueError):
        track_channel(path, _start(g, 0), TrackParams(coh_ms=3))


def test_several_channels_parallel_and_save(tmp_path):
    sats = [SatSignal(prn=3, doppler=-1500, code_phase=50.5, cn0=42, bit_offset_ms=0),
            SatSignal(prn=19, doppler=3200, code_phase=800.25, cn0=38, bit_offset_ms=11)]
    path, g = _file(tmp_path, sats, duration=2.5)
    starts = [_start(g, 0, df=-40), _start(g, 1, dchips=-0.15)]
    tracks = track_all(path, starts, TrackParams(), processes=2)
    assert [tr.prn for tr in tracks] == [3, 19]
    assert tracks[0].bit_boundary == 0 and tracks[1].bit_boundary == 9
    for tr in tracks:
        assert np.mean(tr.data["mode"] == MODE_PLL) > 0.4
    npz = str(tmp_path / "s.npz")
    save(npz, tracks, TrackParams(), path)
    loaded, meta = load(npz)
    assert meta["stage"] == "tracking"
    assert [tr.prn for tr in loaded] == [3, 19]
    np.testing.assert_array_equal(loaded[1].data["ip"], tracks[1].data["ip"])
    assert loaded[1].bit_boundary == 9


@pytest.mark.parametrize("doppler", [0.0, 900.0, -4500.0])
def test_code_replica_used_again(doppler):
    """Replicas serve several periods; the returned offset is the true one, it stays within the
    limit and averages out."""
    from gnsslab.tracking import CodeReplica
    made = []

    def make(ph):
        made.append(ph)
        return [ph]
    c = CodeReplica(1023, make)
    step = 1.023e6 * (1 + doppler / 1575.42e6) / FS
    rem, offs = 0.1, []
    for _ in range(2000):
        n = int(np.ceil((1023 - rem) / step))
        (row,), off = c.get(rem, step, n)
        assert row.size >= n
        assert np.allclose(row[:n] - (rem + step * np.arange(n)), off, atol=1e-6)
        offs.append(off)
        rem += n * step - 1023
    assert max(map(abs, offs)) <= c.LIMIT * 1.01 and abs(np.mean(offs)) < 0.1 * c.LIMIT
    assert len(made) < 2000 * (0.08 if abs(doppler) < 1000 else 0.3)


@pytest.mark.parametrize("system,fs", [("l5", 10e6), ("e6", 12e6), ("l2c", 4e6)])
def test_replicas_of_the_pilot_used_again(tmp_path, monkeypatch, system, fs):
    """Bands with a pilot: far fewer replicas than periods, the same code phase and signal as
    with new replicas in every period."""
    from gnsslab.signalgen import carrier_of, chip_rate_of
    from gnsslab.tracking import ChannelStart, CodeReplica, TrackParams, track_channel
    rate, sec = chip_rate_of(system), 3.0
    sz = Scenario(fs=fs, ppm=0., fc=carrier_of(system, 20), seed=5, sats=[SatSignal(
        prn=20, system=system, doppler=1500., code_phase=300., cn0=44.)])
    path = str(tmp_path / "x.bin")
    generate_file(path, sz, sec, meta=False)
    start = ChannelStart(prn=20, doppler=1503., code_start_sample=300.1 * fs / rate, system=system)
    made, get = [0], CodeReplica.get

    def counted(self, rem, step, n):
        rows, off = get(self, rem, step, n)
        made[0] += self.age == 1
        return rows, off
    monkeypatch.setattr(CodeReplica, "get", counted)
    res = []
    for age in (CodeReplica.MAX_AGE, 1):
        monkeypatch.setattr(CodeReplica, "MAX_AGE", age)
        made[0] = 0
        t = track_channel(path, start, TrackParams(fs=fs))
        assert t.status == "tracking" and t.pilot_from_s is not None
        m, per = t.t > 1.0, rate / 1000
        err = Generator(sz, int(sec * fs)).expected_chips(0, t.data["sample"][m])
        err = (err + per / 2) % per - per / 2
        res.append((made[0] / len(t), err.mean(), np.abs(t.prompt()[m]).mean()))
    (few, e1, p1), (every, e0, p0) = res
    assert every > 0.99 and few < 0.4
    assert abs(e1 - e0) < 0.01 and abs(e1) < 0.03          # chips
    assert 20 * np.log10(p0 / p1) < 0.2


def test_carrier_from_two_tables():
    from gnsslab.tracking import carrier
    for n in (3999, 4001, 16003):
        k = np.arange(n)
        assert np.allclose(carrier(0.3, -1234.5 / FS, n),
                           np.exp(-2j * np.pi * (0.3 - 1234.5 / FS * k)), atol=2e-6)


@pytest.mark.parametrize("system,fs", [("gps", 4e6), ("galileo", 4e6), ("l5", 10e6)])
def test_missing_samples_without_a_warning(tmp_path, system, fs):
    """Samples missing in a live run are zeros: no division 0/0, and no signal is reported."""
    import warnings
    from gnsslab.signalgen import carrier_of, chip_rate_of
    from gnsslab.tracking import ChannelStart, TrackParams, track_channel
    path = str(tmp_path / "x.bin")
    sz = Scenario(fs=fs, ppm=0., fc=carrier_of(system, 20), seed=5, sats=[SatSignal(
        prn=20, system=system, doppler=1500., code_phase=300., cn0=46.)])
    generate_file(path, sz, 3.0, meta=False)
    x = np.memmap(path, dtype=np.int8, mode="r+")
    x[int(2 * fs * 1.5):int(2 * fs * 2.2)] = 0
    x.flush()
    start = ChannelStart(prn=20, doppler=1503., code_start_sample=300.1 * fs / chip_rate_of(system),
                         system=system)
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        t = track_channel(path, start, TrackParams(fs=fs))
    # the C/N0 decides in the gap; the lock value may hold rounding residues of the sums there
    m = (t.t > 1.75) & (t.t < 1.9)
    assert m.any() and not (np.nan_to_num(t.data["cn0"][m]) > 20).any()
    assert np.nanmedian(t.data["lock"][(t.t > 1.0) & (t.t < 1.4)]) > 0.8
