"""Stage 6B, step 1: Galileo E1 codes, signal generator and acquisition."""

import numpy as np
import pytest

from gpslab import galileo as gal
from gpslab.acquisition import AcqParams, acquire
from gpslab.signalgen import SatSignal, Scenario, generate


def test_code_table():
    for prn in (1, 11, 36, 50):
        for comp in "BC":
            c = gal.e1_code(prn, comp)
            assert c.shape == (gal.CODE_LEN,) and set(np.unique(c)) == {-1.0, 1.0}
            assert c.sum() == 0                        # memory codes are balanced
    # first chips as printed in the ICD (Annex C)
    assert gal.hex_start(1, "B") == "F5D710"
    assert gal.hex_start(1, "C") == "B39340"
    with pytest.raises(ValueError):
        gal.e1_code(51)


def test_codes_are_nearly_orthogonal():
    codes = np.stack([gal.e1_code(p, c) for p in range(1, 9) for c in "BC"])
    f = np.fft.fft(codes, axis=1)
    worst = max(np.abs(np.fft.ifft(f[i] * f[j].conj())).max()
                for i in range(len(codes)) for j in range(i + 1, len(codes)))
    assert worst / gal.CODE_LEN < 0.07
    auto = np.abs(np.fft.ifft(f[0] * f[0].conj()))
    assert auto[0] == pytest.approx(gal.CODE_LEN) and np.sort(auto)[-2] < 0.07 * gal.CODE_LEN


def test_boc_subcarrier_and_secondary_code():
    assert list(gal.subcarrier(np.array([0.0, 0.25, 0.5, 0.75, 1.0, 1.6]))) == \
        [1, 1, -1, -1, 1, -1]
    assert gal.SECONDARY_E1C.size == 25
    r = gal.sampled_code(3, 4.092e6, 8, code_phase=0.0)      # 4 samples per chip
    c = gal.e1_code(3)[:2]
    assert list(r) == [c[0], c[0], -c[0], -c[0], c[1], c[1], -c[1], -c[1]]


@pytest.fixture(scope="module")
def mixed():
    sats = [SatSignal(prn=11, system="galileo", doppler=1830.0, code_phase=1234.5, cn0=40.0),
            SatSignal(prn=24, system="galileo", doppler=-2710.0, code_phase=3900.2, cn0=36.0),
            SatSignal(prn=5, doppler=900.0, code_phase=300.0, cn0=42.0)]
    sz = Scenario(fs=4e6, ppm=0.4, seed=3, sats=sats)
    iq = generate(sz, int(0.12 * sz.fs))
    return sz, iq - iq.mean()


def test_galileo_acquisition(mixed):
    sz, iq = mixed
    res = acquire(iq, gal.acq_params(sz.fs, ms=40))
    assert [k.prn for k in res.found()] == [11, 24]
    for s in sz.sats[:2]:
        k = res.channel(s.prn)
        assert k.doppler == pytest.approx(sz.measured_doppler(s), abs=30)
        assert k.code_phase_chips == pytest.approx(s.code_phase, abs=0.1)
        assert s.cn0 - 6 < k.cn0_dbhz < s.cn0 + 1
    # the GPS search still finds only the GPS satellite
    assert [k.prn for k in acquire(iq, AcqParams(fs=sz.fs, ms=20)).found()] == [5]


def test_cli_synth_and_acq(tmp_path, capsys):
    from gpslab.cli import main
    path = str(tmp_path / "mix.bin")
    assert main(["synth", path, "--duration", "0.2", "--count", "3", "--galileo", "3",
                 "--seed", "9", "--random-bits"]) == 0
    assert main(["acq", path, "--system", "galileo"]) == 0
    out = capsys.readouterr().out
    assert "Galileo E1" in out and "Found: 3 satellites: E" in out
    assert "false alarms: none" in out


# --------------------------------------------------------------------------- step 2: tracking

def _galileo_file(tmp_path, cn0, duration=3.0, seed=3):
    from gpslab.signalgen import generate_file
    rng = np.random.default_rng(1)
    bits = rng.choice([-1.0, 1.0], 2000)
    s = SatSignal(prn=11, system="galileo", doppler=1830.0, doppler_rate=-0.5,
                  code_phase=1234.5, cn0=cn0, nav_bits=bits, carrier_phase=1.0)
    sz = Scenario(fs=4e6, ppm=0.4, seed=seed, sats=[s])
    path = str(tmp_path / f"gal_{cn0:g}.bin")
    generate_file(path, sz, duration)
    return path, sz, s, bits


@pytest.mark.parametrize("cn0, min_agree", [(40.0, 0.999), (30.0, 0.95)])
def test_galileo_tracking(tmp_path, cn0, min_agree):
    from gpslab.galtracking import symbols
    from gpslab.signalgen import Generator
    from gpslab.tracking import MODE_PLL, ChannelStart, TrackParams, track_channel
    path, sz, s, bits = _galileo_file(tmp_path, cn0)
    start = ChannelStart(11, sz.measured_doppler(s) + 20, (s.code_phase + 0.08) * sz.fs / 1.023e6,
                         system="galileo")
    tr = track_channel(path, start, TrackParams(fs=sz.fs))
    assert tr.status == "tracking" and tr.system == "galileo" and tr.name == "E11"
    assert tr.pll_from_s is not None and tr.pll_from_s < 1.0
    d = tr.data
    pll = d["mode"] == MODE_PLL
    g = Generator(sz, 1)
    f_err = (d["f_carrier"] - g.expected_doppler(0, d["sample"]))[pll]
    assert abs(f_err.mean()) < 0.5 and f_err.std() < 4.0
    chips = g.expected_chips(0, d["sample"])
    code_err = (chips - np.round(chips / gal.CODE_LEN) * gal.CODE_LEN)[pll]
    assert np.abs(code_err).max() < 0.05                 # chips (BOC: narrow peak)
    assert np.nanmedian(d["cn0"][pll]) == pytest.approx(cn0, abs=1.5)
    # symbols after the PLL has settled (50 periods = 0.2 s)
    ok = pll.copy()
    ok[:np.argmax(pll) + 50] = False
    period = np.round(chips / gal.CODE_LEN).astype(int)
    truth = bits[period[ok] % len(bits)]
    assert np.mean(symbols(tr)[ok] == truth) >= min_agree


def test_secondary_alignment_finds_offset():
    from gpslab.galtracking import secondary_alignment
    rng = np.random.default_rng(4)
    k0, true_a = 37, 11
    k = k0 + np.arange(200)
    p = gal.SECONDARY_E1C[(k - true_a) % 25] * np.exp(1j * (0.3 + 2 * np.pi * 3.0 * k * 0.004))
    p = p + 0.7 * (rng.standard_normal(200) + 1j * rng.standard_normal(200))
    score = secondary_alignment(p, k0)
    assert int(np.argmax(score)) == true_a
    assert score[true_a] > 1.5 * np.sort(score)[-2]


def test_galileo_tracking_rejects_noise(tmp_path):
    """No Galileo signal: the channel must give up, not lock onto noise."""
    from gpslab.signalgen import generate_file
    from gpslab.tracking import ChannelStart, TrackParams, track_channel
    sz = Scenario(fs=4e6, seed=5, sats=[SatSignal(prn=3, doppler=500, code_phase=100, cn0=45)])
    path = str(tmp_path / "noise.bin")
    generate_file(path, sz, 4.0)
    tr = track_channel(path, ChannelStart(19, 1000.0, 5000.0, system="galileo"),
                       TrackParams(fs=4e6))
    assert tr.status.startswith("lost") and tr.pll_from_s is None


def test_cli_track_galileo(tmp_path, capsys):
    from gpslab.cli import main
    from gpslab.tracking import load
    path = str(tmp_path / "mix.bin")
    npz = str(tmp_path / "tracks.npz")
    assert main(["synth", path, "--duration", "2", "--count", "3", "--galileo", "2",
                 "--seed", "9", "--random-bits"]) == 0
    assert main(["track", path, "--system", "galileo", "--processes", "1", "--npz", npz]) == 0
    out = capsys.readouterr().out
    assert "Tracking Galileo E" in out and out.count("tracking\n") >= 2
    tracks, meta = load(npz)
    assert {t.system for t in tracks} == {"galileo"} and "id" in tracks[0].data
