"""Tests des C/A-Code-Generators gegen IS-GPS-200 und bekannte Codeeigenschaften."""

import numpy as np
import pytest

from gpslab.cacode import ERSTE_CHIPS_OKTAL, ca_code, ca_code_bits, erste_chips_oktal, sampled_code


@pytest.mark.parametrize("prn", range(1, 33))
def test_erste_10_chips_laut_is_gps_200(prn):
    assert erste_chips_oktal(prn) == ERSTE_CHIPS_OKTAL[prn]


@pytest.mark.parametrize("prn", range(1, 33))
def test_balance_512_einsen(prn):
    # Gold-Codes der Länge 1023: 512 Einsen, 511 Nullen
    assert int(ca_code_bits(prn).sum()) == 512


def _zyklische_korrelation(a, b):
    return np.round(np.real(np.fft.ifft(np.fft.fft(a) * np.conj(np.fft.fft(b))))).astype(int)


@pytest.mark.parametrize("prn", [1, 7, 19, 32])
def test_autokorrelation_dreiwertig(prn):
    r = _zyklische_korrelation(ca_code(prn), ca_code(prn))
    assert r[0] == 1023
    assert set(r[1:].tolist()) <= {-1, -65, 63}


def test_kreuzkorrelation_beschraenkt():
    for a, b in [(1, 2), (5, 17), (12, 31), (3, 30)]:
        r = _zyklische_korrelation(ca_code(a), ca_code(b))
        assert set(r.tolist()) <= {-1, -65, 63}


def test_ungueltige_prn():
    with pytest.raises(ValueError):
        ca_code(33)


def test_abtastung():
    # Bei fs = 1,023 MHz entspricht ein Sample genau einem Chip
    np.testing.assert_array_equal(sampled_code(5, 1.023e6, 1023), ca_code(5))
    # Bei 4 MS/s: 4000 Samples überdecken genau 1023 Chips
    s = sampled_code(5, 4e6, 4000)
    assert s.size == 4000 and s[0] == ca_code(5)[0] and s[-1] == ca_code(5)[-1]
