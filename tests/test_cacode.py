"""Tests of the C/A code generator against IS-GPS-200 and known code properties."""

import numpy as np
import pytest

from gnsslab import cacode
from gnsslab.cacode import FIRST_CHIPS_OCTAL, ca_code, ca_code_bits, first_chips_octal, sampled_code


@pytest.mark.parametrize("prn", range(1, 33))
def test_first_10_chips_per_is_gps_200(prn):
    assert first_chips_octal(prn) == FIRST_CHIPS_OCTAL[prn]


@pytest.mark.parametrize("prn", range(1, 33))
def test_balance_512_ones(prn):
    # Gold codes of length 1023: 512 ones, 511 zeros
    assert int(ca_code_bits(prn).sum()) == 512


def _cyclic_correlation(a, b):
    return np.round(np.real(np.fft.ifft(np.fft.fft(a) * np.conj(np.fft.fft(b))))).astype(int)


@pytest.mark.parametrize("prn", [1, 7, 19, 32])
def test_autocorrelation_three_valued(prn):
    r = _cyclic_correlation(ca_code(prn), ca_code(prn))
    assert r[0] == 1023
    assert set(r[1:].tolist()) <= {-1, -65, 63}


def test_cross_correlation_bounded():
    for a, b in [(1, 2), (5, 17), (12, 31), (3, 30)]:
        r = _cyclic_correlation(ca_code(a), ca_code(b))
        assert set(r.tolist()) <= {-1, -65, 63}


def test_invalid_prn():
    with pytest.raises(ValueError):
        ca_code(33)


def test_sampling():
    # at fs = 1.023 MHz one sample is exactly one chip
    np.testing.assert_array_equal(sampled_code(5, 1.023e6, 1023), ca_code(5))
    # at 4 MS/s: 4000 samples cover exactly 1023 chips
    s = sampled_code(5, 4e6, 4000)
    assert s.size == 4000 and s[0] == ca_code(5)[0] and s[-1] == ca_code(5)[-1]


# first 10 chips (octal) of the SBAS codes, RTCA DO-229 appendix A
SBAS_FIRST_CHIPS_OCTAL = {
    120: 0o671, 121: 0o536, 122: 0o1510, 123: 0o1545, 124: 0o160, 125: 0o701,
    126: 0o13, 127: 0o1060, 128: 0o245, 129: 0o527, 130: 0o1436, 131: 0o1226,
    132: 0o1257, 133: 0o46, 134: 0o1071, 135: 0o561, 136: 0o1037, 137: 0o770,
    138: 0o1327, 139: 0o1472, 140: 0o124, 141: 0o366, 142: 0o133, 143: 0o465,
    144: 0o717, 145: 0o217, 146: 0o1742, 147: 0o1422, 148: 0o1442,
}


def test_sbas_codes_first_chips_and_family():
    for prn, want in SBAS_FIRST_CHIPS_OCTAL.items():
        bits = cacode.ca_code_bits(prn)
        assert int("".join(map(str, bits[:10])), 2) == want, prn
    # same Gold family: cross-correlation with GPS codes stays at the three values
    a = cacode.ca_code(123)
    for prn in (1, 17, 32, 136):
        b = cacode.ca_code(prn)
        cc = {int(round(np.dot(a, np.roll(b, k)))) for k in range(1023)}
        assert cc <= {-65, -1, 63}, prn
