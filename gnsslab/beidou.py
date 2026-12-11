"""Stage 7 – BeiDou-3 B1C Open Service signal.

BeiDou-3 MEO and IGSO satellites transmit B1C on 1575.42 MHz, the carrier of
GPS L1 and Galileo E1, so every HackRF recording for GPS already contains it
(BDS-SIS-ICD-B1C-1.0, China Satellite Navigation Office, 2017).

* **Codes.** Truncated Weil codes: 10230 chips at 1.023 Mchip/s, 10 ms per
  period. A Weil code of prime length N is W(k; w) = L(k) xor L((k + w) mod N),
  with L the Legendre sequence (1 where k is a non-zero quadratic residue
  mod N). The ranging code takes 10230 chips of the 10243-chip Weil code from
  the truncation point p on. Each PRN has its own w and p for the data and
  the pilot component (ICD tables 5-2, 5-3; stored in
  resources/beidou_b1c_codes.txt).

* **Two components.** B1C_data carries B-CNAV1 (100 symbols/s, one symbol
  per code period) with 1/4 of the power. B1C_pilot carries no data but a
  1800-chip secondary code (one chip per 10 ms, 18 s = one message frame)
  with 3/4 of the power. The pilot is in **quadrature** to the data
  (Galileo E1-B and E1-C are in phase).

* **Subcarrier.** Data: sine BOC(1,1). Pilot: QMBOC(6,1,4/33), i.e. BOC(1,1)
  with 29/44 of the total power plus BOC(6,1) with 1/11, in quadrature to it.
  At the HackRF's 4 MS/s only the BOC(1,1) parts are in the band; the
  receiver uses BOC(1,1) replicas for both.

Signal model as used here (power normalised, BOC(6,1) part left out):

    s(t) = ½·d(t)·c_d(t)·sc(t) + j·√(29/44)·c_s(t)·c_p(t)·sc(t)

Logic level 1 is sent as −1, 0 as +1 (ICD table 4-3).
"""

from __future__ import annotations

from functools import lru_cache
from importlib import resources

import numpy as np

from .constants import F_CHIP

CODE_LEN = 10230                # chips per primary code period
WEIL_LEN = 10243                # length of the Weil code the primary codes are cut from
SEC_LEN = 1800                  # secondary code chips (pilot), one per primary period
SEC_WEIL_LEN = 3607
PERIOD_S = CODE_LEN / F_CHIP    # 10 ms
PERIOD_MS = 10
SYMBOL_RATE = 100.0             # B-CNAV1 symbols per second
FRAME_S = 18.0                  # one B-CNAV1 frame = one secondary code period
N_CODES = 63
PRNS = tuple(range(19, 59))     # BeiDou-3 MEO/IGSO PRNs (B1C is not sent by GEOs, 59-63)

# power share of the components (ICD table 4-2)
P_DATA = 1.0 / 4.0
P_PILOT_A = 29.0 / 44.0         # BOC(1,1) part of the pilot


@lru_cache(maxsize=1)
def code_table() -> dict:
    """{(component, prn): (w, p, first24_octal, last24_octal)} from the ICD tables."""
    text = resources.files("gnsslab").joinpath("resources/beidou_b1c_codes.txt").read_text()
    out = {}
    for line in text.splitlines():
        if not line.strip() or line.startswith("#"):
            continue
        comp, prn, w, p, first, last = line.split()
        out[(comp, int(prn))] = (int(w), int(p), first, last)
    if len(out) != 3 * N_CODES:
        raise ValueError(f"beidou_b1c_codes.txt: {len(out)} entries instead of {3 * N_CODES}")
    return out


@lru_cache(maxsize=2)
def legendre(n: int) -> np.ndarray:
    """Legendre sequence of prime length n: 1 where k ≠ 0 is a quadratic residue (0/1)."""
    seq = np.zeros(n, dtype=np.uint8)
    seq[(np.arange(1, n, dtype=np.int64) ** 2) % n] = 1
    seq[0] = 0
    return seq


def weil_bits(n: int, w: int, p: int, length: int) -> np.ndarray:
    """Truncated Weil code (ICD eq. 5-1 to 5-3) as logic bits 0/1."""
    leg = legendre(n)
    k = (np.arange(length, dtype=np.int64) + p - 1) % n
    return leg[k] ^ leg[(k + w) % n]


@lru_cache(maxsize=256)
def _code_bits(component: str, prn: int) -> np.ndarray:
    if not 1 <= prn <= N_CODES:
        raise ValueError(f"BeiDou PRN {prn} outside 1-{N_CODES}")
    comp = {"D": "data", "P": "pilot", "S": "secondary"}.get(component.upper()[:1])
    if comp is None:
        raise ValueError(f"component {component!r} (data, pilot or secondary)")
    w, p, _, _ = code_table()[(comp, prn)]
    if comp == "secondary":
        return weil_bits(SEC_WEIL_LEN, w, p, SEC_LEN)
    return weil_bits(WEIL_LEN, w, p, CODE_LEN)


def b1c_code(prn: int, component: str = "data") -> np.ndarray:
    """Primary code of B1C_data or B1C_pilot, or the pilot's secondary code, as ±1."""
    return (1.0 - 2.0 * _code_bits(component, prn)).astype(np.float32)


def octal_chips(prn: int, component: str = "data", last: bool = False) -> str:
    """First (or last) 24 chips as 8 octal digits, as printed in the ICD."""
    bits = _code_bits(component, prn)
    b = bits[-24:] if last else bits[:24]
    return "".join(str(4 * b[i] + 2 * b[i + 1] + b[i + 2]) for i in range(0, 24, 3))


def subcarrier(chips: np.ndarray) -> np.ndarray:
    """Sine BOC(1,1) subcarrier at continuous code phase [chips]: +1, then −1 per chip."""
    return 1.0 - 2.0 * (np.floor(2.0 * chips) % 2)


def sampled_code(prn: int, fs: float, n: int, component: str = "data",
                 code_phase: float = 0.0, chip_rate: float = F_CHIP,
                 boc: bool = True) -> np.ndarray:
    """B1C replica (primary code × BOC(1,1)) sampled at fs for n samples.

    code_phase: code phase [chips] at the first sample.
    """
    chips = code_phase + np.arange(n) * (chip_rate / fs)
    code = b1c_code(prn, component)
    c = code[np.floor(chips).astype(np.int64) % CODE_LEN]
    if boc:
        c = c * subcarrier(chips)
    return c.astype(np.float32)


def replicas(prn: int, fs: float, n: int) -> np.ndarray:
    """Replicas for the acquisition: pilot and data, shape [2, n].

    Pilot and data are in quadrature; the acquisition takes |correlation|²,
    so the carrier phase does not matter and both powers simply add.
    """
    return np.stack([sampled_code(prn, fs, n, "pilot"), sampled_code(prn, fs, n, "data")])


def acq_params(fs: float = 4e6, ms: int = 80, **kw):
    """Acquisition settings for B1C: 10 ms blocks need 50 Hz Doppler steps."""
    from .acquisition import AcqParams
    kw.setdefault("doppler_step", 50.0)
    kw.setdefault("prns", PRNS)
    return AcqParams(fs=fs, ms=ms, system="beidou", **kw)
