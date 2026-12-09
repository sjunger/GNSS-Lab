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
