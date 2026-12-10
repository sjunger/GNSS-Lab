"""Stage 6D – SBAS (EGNOS): signal, messages and corrections.

EGNOS satellites are geostationary and transmit on L1 with C/A codes of the
GPS family (PRN 120–148 here). They carry no ranging message of their own
here; they carry corrections and integrity data for GPS:

Signal
------
250 bit/s, convolutionally encoded with rate 1/2 (constraint length 7,
polynomials 171 and 133 octal, like Galileo I/NAV) to 500 symbols/s – one
symbol every 2 code periods, no interleaving. The tracking is the GPS
tracking with a symbol length of 2 ms instead of a bit length of 20 ms.

Messages
--------
Every second one message of 250 bits: 8-bit preamble, 6-bit message type,
212 data bits, 24-bit CRC-24Q (as Galileo). The preambles of three
consecutive messages are 0x53, 0x9A, 0xC6.

Decoded here (RTCA DO-229): type 0 (do not use), 1 (PRN mask), 2–5 (fast
corrections), 24 (long-term half), 25 (long-term corrections), 63 (null);
other types are counted. The ionospheric grid (types 18/26) is counted but
not applied: the GPS broadcast model (Klobuchar) stays in use.

Corrections (applied in the position, stage 4)
----------------------------------------------
- fast correction PRC [m] (types 2–5): added to the pseudorange; it mainly
  holds the fast part of the satellite clock error;
- long-term correction (type 25): δx, δy, δz [m] are added to the satellite
  position from the broadcast ephemeris, δaf0 (+ δaf1) [s] to its clock –
  valid only for the ephemeris with the same IODE.

EGNOS works in test mode as long as it sends type 0; this program then
does not use the corrections unless explicitly asked to (`use_test`).
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np

from .inav import crc24q
from .tracking import ChannelTracker, TrackParams

PRNS = tuple(range(120, 149))
EGNOS_PRNS = (121, 123, 126, 136)        # EGNOS satellites in recent years
PREAMBLES = (0x53, 0x9A, 0xC6)
MSG_BITS = 250
SYMBOLS_PER_MSG = 500
NAMES = {0: "do not use (test)", 1: "PRN mask", 2: "fast corrections", 3: "fast corrections",
         4: "fast corrections", 5: "fast corrections", 6: "integrity", 7: "degradation of the "
         "fast corrections", 9: "GEO navigation", 10: "degradation parameters",
         12: "SBAS time / UTC", 17: "GEO almanacs", 18: "ionospheric grid mask",
         24: "fast + long-term corrections", 25: "long-term corrections",
         26: "ionospheric delays", 27: "service message", 28: "clock/ephemeris covariance",
         62: "internal test", 63: "null message"}
PRC_LSB = 0.125                         # m
FAST_TIMEOUT_S = 18.0                   # en route / non-precision approach: 18 s
LONG_TIMEOUT_S = 360.0


# ---------------------------------------------------------------------------
# tracking: GPS loop, symbols of 2 ms
# ---------------------------------------------------------------------------
class SbasTracker(ChannelTracker):
    """GPS tracking for SBAS signals: symbol boundary instead of bit boundary
    (every 2 code periods), coherent integration over one symbol."""

    SYSTEM = "sbas"
    SYNC_PERIOD = 2

    def __init__(self, source, start, par: TrackParams, capacity: int = 0,
                 window_ms: Optional[int] = None):
        from dataclasses import replace
        # Tested on a real recording (EGNOS PRN 121/136, about 33 dB-Hz): the
        # false-lock detector of the GPS loop (made for 20 ms bits) causes phase
        # slips with 2 ms symbols; PLL 5 Hz with a weak FLL assist holds the
        # phase: 57 of 58 messages instead of 30.
        # At 30 dB-Hz the symbol boundary needs about 9 s of statistics: wait
        # up to 15 s before the channel is given up.
        par = replace(par, coh_ms=2, bitsync_ms=min(par.bitsync_ms, 600), bn_pll=5.0,
                      bn_fll=0.5, false_lock_hz=1e9,
                      bitsync_max_ms=max(par.bitsync_max_ms, 15000))
        super().__init__(source, start, par, capacity, window_ms)

    def _boundary(self, hist: np.ndarray) -> Optional[int]:
        """Two positions only: symbol changes pile up at one of them (about
        every second symbol), noise spreads evenly over both. Without a signal
        the difference of the two counts is about √(sum); a difference of more
        than 6 of these standard deviations is taken as the boundary. (A fixed
        ratio failed at 30 dB-Hz, where noise reversals are frequent: S148 on a
        real recording, 2143 against 1588.)"""
        a, b = float(hist[0]), float(hist[1])
        if a + b < 40 or abs(a - b) < 6.0 * np.sqrt(a + b):
            return None
        return 0 if a > b else 1


def soft_symbols(track) -> Tuple[np.ndarray, np.ndarray]:
    """Soft symbols (sum of the prompt I over the 2 code periods of a symbol)
    from the PLL part of a track, and the code period index of each symbol."""
    d = track.data
    ip = np.asarray(d["ip"], dtype=np.float64)
    mode = np.asarray(d["mode"])
    if track.bit_boundary is None:
        return np.zeros(0), np.zeros(0, dtype=np.int64)
    k = np.arange(len(ip))
    first = np.flatnonzero((mode == 1) & ((k - track.bit_boundary) % 2 == 0))
    first = first[first + 1 < len(ip)]
    first = first[mode[first + 1] == 1]
    sym = ip[first] + ip[first + 1]
    good = np.isfinite(sym)
    return sym[good], first[good]


# ---------------------------------------------------------------------------
# Viterbi for the continuous stream
# ---------------------------------------------------------------------------
G1, G2 = 0o171, 0o133


def _parity(x: int) -> int:
    return bin(x).count("1") & 1


def _tables(invert_g2: bool):
    out = np.zeros((64, 2, 2), dtype=np.int8)
    for s in range(64):
        for b in (0, 1):
            reg = (b << 6) | s
            out[s, b] = (_parity(reg & G1), _parity(reg & G2) ^ int(invert_g2))
    return out


def conv_encode(bits: Sequence[int], invert_g2: bool = False) -> np.ndarray:
    out_t = _tables(invert_g2)
    s = 0
    out = np.empty(2 * len(bits), dtype=np.uint8)
    for i, b in enumerate(bits):
        out[2 * i:2 * i + 2] = out_t[s, int(b)]
        s = ((int(b) << 6) | s) >> 1
    return out


def viterbi_stream(soft: np.ndarray, invert_g2: bool = False) -> Tuple[np.ndarray, float]:
    """Most likely bits of a continuous symbol stream (positive = bit 0); the
    start state is unknown. Returns (bits, quality 0…1)."""
    n = len(soft) // 2
    exp = 1.0 - 2.0 * _tables(invert_g2).astype(np.float64)
    d = np.arange(64)
    b = d >> 5
    p0, p1 = 2 * (d & 31), 2 * (d & 31) + 1
    e0, e1 = exp[p0, b], exp[p1, b]
    metric = np.zeros(64)
    choice = np.zeros((n, 64), dtype=np.int8)
    y = soft[:2 * n].reshape(n, 2)
    for i in range(n):
        c0 = metric[p0] + e0 @ y[i]
        c1 = metric[p1] + e1 @ y[i]
        choice[i] = c1 > c0
        metric = np.maximum(c0, c1)
        metric -= metric.max()
    s = int(np.argmax(metric))
    bits = np.zeros(n, dtype=np.uint8)
    for i in range(n - 1, -1, -1):
        bits[i] = s >> 5
        s = 2 * (s & 31) + int(choice[i, s])
    # quality: agreement of the re-encoded bits with the symbols
    enc = 1.0 - 2.0 * conv_encode(bits, invert_g2)
    norm = float(np.abs(y).sum()) or 1.0
    return bits, float((enc[6:] * soft[6:2 * n]).sum() / norm)


# ---------------------------------------------------------------------------
# messages
# ---------------------------------------------------------------------------
@dataclass
class Message:
    prn: int
    symbol: int                         # index of its first symbol in the stream
    sample: float                       # sample of its first symbol (time stamp)
    bits: np.ndarray                    # 250 bits
    mt: int = -1
    crc_ok: bool = False
    t: Optional[float] = None           # GPS time of reception (if known)

    @property
    def data(self) -> np.ndarray:
        return self.bits[14:226]


@dataclass
class SbasChannel:
    prn: int
    messages: List[Message] = field(default_factory=list)
    quality: float = 0.0
    note: str = ""

    def counts(self) -> Dict[int, int]:
        out: Dict[int, int] = {}
        for m in self.messages:
            if m.crc_ok:
                out[m.mt] = out.get(m.mt, 0) + 1
        return out


def _value(bits: np.ndarray) -> int:
    v = 0
    for b in bits:
        v = (v << 1) | int(b)
    return v


def _signed(bits: np.ndarray) -> int:
    v = _value(bits)
    return v - (1 << len(bits)) if bits[0] else v


def find_messages(bits: np.ndarray) -> List[Tuple[int, bool]]:
    """Message starts (bit index, inverted) with a valid CRC."""
    out: List[Tuple[int, bool]] = []
    pre = {p: np.array([(p >> (7 - i)) & 1 for i in range(8)], dtype=np.uint8)
           for p in PREAMBLES}
    for inv in (False, True):
        b = bits ^ np.uint8(inv)
        for i in range(0, len(b) - MSG_BITS + 1):
            if not any(np.array_equal(b[i:i + 8], p) for p in pre.values()):
                continue
            if crc24q(b[i:i + 226]) == _value(b[i + 226:i + 250]):
                out.append((i, inv))
    return out


def decode_track(track) -> SbasChannel:
    """Symbols → bits (both symbol pairings, both G2 conventions) → messages."""
    ch = SbasChannel(prn=track.prn)
    soft, k = soft_symbols(track)
    if len(soft) < 2 * SYMBOLS_PER_MSG:
        ch.note = "too few symbols"
        return ch
    best = None
    for shift in (0, 1):
        for inv_g2 in (False, True):
            bits, q = viterbi_stream(soft[shift:], inv_g2)
            starts = find_messages(bits)
            if best is None or len(starts) > len(best[0]):
                best = (starts, bits, shift, q)
    starts, bits, shift, q = best
    ch.quality = q
    samples = np.asarray(track.data["sample"], dtype=np.float64)
    for i, inv in starts:
        b = bits[i:i + MSG_BITS] ^ np.uint8(inv)
        sym = shift + 2 * i
        m = Message(prn=track.prn, symbol=sym, sample=float(samples[k[sym]]), bits=b,
                    mt=_value(b[8:14]), crc_ok=True)
        ch.messages.append(m)
    if not ch.messages:
        ch.note = "no message with a valid CRC"
    return ch


# ---------------------------------------------------------------------------
# message contents
# ---------------------------------------------------------------------------
def prn_mask(data: np.ndarray) -> Tuple[List[int], int]:
    """Type 1: PRNs in mask order (GPS 1–37, GLONASS slots as 37+n, SBAS
    120–158) and IODP."""
    prns = []
    for i in range(210):
        if data[i]:
            prns.append(i + 1)          # slot = GPS PRN 1–37, GLONASS 38–61, SBAS PRN
    return prns, _value(data[210:212])


def fast_corrections(mt: int, data: np.ndarray) -> dict:
    """Types 2–5: IODF, IODP, 13 corrections [m] and UDREI for the mask
    entries 13·(mt−2) … 13·(mt−2)+12."""
    iodf, iodp = _value(data[0:2]), _value(data[2:4])
    prc = [_signed(data[4 + 12 * j:16 + 12 * j]) * PRC_LSB for j in range(13)]
    udrei = [_value(data[160 + 4 * j:164 + 4 * j]) for j in range(13)]
    return {"iodf": iodf, "iodp": iodp, "first": 13 * (mt - 2), "prc": prc, "udrei": udrei}


def long_term_half(h: np.ndarray) -> List[dict]:
    """One half (106 bits) of type 25 (or of type 24): corrections per mask
    entry. Velocity code 0: two satellites, position and clock; 1: one
    satellite with rates."""
    out: List[dict] = []
    if h[0] == 0:
        for j in range(2):
            o = 1 + 51 * j
            idx = _value(h[o:o + 6])
            if idx == 0:
                continue
            out.append({"mask_no": idx, "iode": _value(h[o + 6:o + 14]),
                        "dx": _signed(h[o + 14:o + 23]) * 0.125,
                        "dy": _signed(h[o + 23:o + 32]) * 0.125,
                        "dz": _signed(h[o + 32:o + 41]) * 0.125,
                        "daf0": _signed(h[o + 41:o + 51]) * 2.0 ** -31,
                        "dvx": 0.0, "dvy": 0.0, "dvz": 0.0, "daf1": 0.0, "t0": None,
                        "iodp": _value(h[103:105])})
    else:
        idx = _value(h[1:7])
        if idx:
            out.append({"mask_no": idx, "iode": _value(h[7:15]),
                        "dx": _signed(h[15:26]) * 0.125, "dy": _signed(h[26:37]) * 0.125,
                        "dz": _signed(h[37:48]) * 0.125,
                        "daf0": _signed(h[48:59]) * 2.0 ** -31,
                        "dvx": _signed(h[59:67]) * 2.0 ** -11,
                        "dvy": _signed(h[67:75]) * 2.0 ** -11,
                        "dvz": _signed(h[75:83]) * 2.0 ** -11,
                        "daf1": _signed(h[83:91]) * 2.0 ** -39,
                        "t0": _value(h[91:104]) * 16.0, "iodp": _value(h[104:106])})
    return out


# ---------------------------------------------------------------------------
# ionospheric grid (types 18 and 26)
# IGP band definitions of RTCA DO-229 appendix A, as tabulated in RTKLIB
# (src/sbas.c, T. Takasu, BSD-2-Clause): per band the meridians (bands 0–8)
# or parallels (bands 9–10) with their latitudes / longitudes and the mask
# bit numbers 1–201 that belong to them.
# ---------------------------------------------------------------------------
_X1 = (-75, -65, -55, -50, -45, -40, -35, -30, -25, -20, -15, -10, -5, 0, 5, 10, 15, 20,
       25, 30, 35, 40, 45, 50, 55, 65, 75, 85)
_X2 = tuple(range(-55, 56, 5))
_X3 = _X1[:-1]
_X4 = (-85,) + _X1[:-1]
_X5 = tuple(range(-180, 180, 5))
_X6 = tuple(range(-180, 180, 10))
_X7 = tuple(range(-180, 180, 30))
_X8 = tuple(range(-170, 180, 30))
_B = {1: _X1, 2: _X2, 3: _X3, 4: _X4}
# bands 0–8: (longitude, latitude list, first bit, last bit)
_BANDS_0_8 = [
    [(-180, 1, 1, 28), (-175, 2, 29, 51), (-170, 3, 52, 78), (-165, 2, 79, 101),
     (-160, 3, 102, 128), (-155, 2, 129, 151), (-150, 3, 152, 178), (-145, 2, 179, 201)],
    [(-140, 4, 1, 28), (-135, 2, 29, 51), (-130, 3, 52, 78), (-125, 2, 79, 101),
     (-120, 3, 102, 128), (-115, 2, 129, 151), (-110, 3, 152, 178), (-105, 2, 179, 201)],
    [(-100, 3, 1, 27), (-95, 2, 28, 50), (-90, 1, 51, 78), (-85, 2, 79, 101),
     (-80, 3, 102, 128), (-75, 2, 129, 151), (-70, 3, 152, 178), (-65, 2, 179, 201)],
    [(-60, 3, 1, 27), (-55, 2, 28, 50), (-50, 4, 51, 78), (-45, 2, 79, 101),
     (-40, 3, 102, 128), (-35, 2, 129, 151), (-30, 3, 152, 178), (-25, 2, 179, 201)],
    [(-20, 3, 1, 27), (-15, 2, 28, 50), (-10, 3, 51, 77), (-5, 2, 78, 100),
     (0, 1, 101, 128), (5, 2, 129, 151), (10, 3, 152, 178), (15, 2, 179, 201)],
    [(20, 3, 1, 27), (25, 2, 28, 50), (30, 3, 51, 77), (35, 2, 78, 100),
     (40, 4, 101, 128), (45, 2, 129, 151), (50, 3, 152, 178), (55, 2, 179, 201)],
    [(60, 3, 1, 27), (65, 2, 28, 50), (70, 3, 51, 77), (75, 2, 78, 100),
     (80, 3, 101, 127), (85, 2, 128, 150), (90, 1, 151, 178), (95, 2, 179, 201)],
    [(100, 3, 1, 27), (105, 2, 28, 50), (110, 3, 51, 77), (115, 2, 78, 100),
     (120, 3, 101, 127), (125, 2, 128, 150), (130, 4, 151, 178), (135, 2, 179, 201)],
    [(140, 3, 1, 27), (145, 2, 28, 50), (150, 3, 51, 77), (155, 2, 78, 100),
     (160, 3, 101, 127), (165, 2, 128, 150), (170, 3, 151, 177), (175, 2, 178, 200)],
]
# bands 9–10: (latitude, longitude list, first bit, last bit)
_BANDS_9_10 = [
    [(60, _X5, 1, 72), (65, _X6, 73, 108), (70, _X6, 109, 144), (75, _X6, 145, 180),
     (85, _X7, 181, 192)],
    [(-60, _X5, 1, 72), (-65, _X6, 73, 108), (-70, _X6, 109, 144), (-75, _X6, 145, 180),
     (-85, _X8, 181, 192)],
]
# σ² of the grid ionospheric vertical error per GIVEI 0–14 [m²]
SIGMA2_GIVE = (0.0084, 0.0333, 0.0749, 0.1331, 0.2079, 0.2994, 0.4075, 0.5322, 0.6735,
               0.8315, 1.1974, 1.8709, 3.326, 20.787, 187.0826)
IONO_TIMEOUT_S = 600.0
# fast correction degradation factor a per AI 0–15 (type 7) [m/s²]
FC_DEGRADATION = (0.0, 0.00005, 0.00009, 0.00012, 0.00015, 0.0002, 0.0003, 0.00045,
                  0.0006, 0.0009, 0.0015, 0.0021, 0.0027, 0.0033, 0.0046, 0.0058)


def igp_position(band: int, bit: int) -> Optional[Tuple[int, int]]:
    """(latitude, longitude) [°] of mask bit 1–201 of an IGP band."""
    if 0 <= band <= 8:
        for lon, xi, b0, b1 in _BANDS_0_8[band]:
            if b0 <= bit <= b1:
                return _B[xi][bit - b0], lon
    elif band in (9, 10):
        for lat, lons, b0, b1 in _BANDS_9_10[band - 9]:
            if b0 <= bit <= b1:
                return lat, lons[bit - b0]
    return None


def igp_mask(data: np.ndarray) -> Tuple[int, int, List[Tuple[int, int]]]:
    """Type 18: (band, IODI, IGP positions in mask order)."""
    band, iodi = _value(data[4:8]), _value(data[8:10])
    pts = []
    for i in range(1, 202):
        if data[9 + i]:
            p = igp_position(band, i)
            if p is not None:
                pts.append(p)
    return band, iodi, pts


def iono_delays(data: np.ndarray) -> dict:
    """Type 26: band, block, IODI and 15 (vertical delay [m] or None, GIVEI)."""
    vals = []
    for i in range(15):
        o = 8 + 13 * i
        dl, gv = _value(data[o:o + 9]), _value(data[o + 9:o + 13])
        vals.append((None if dl == 511 else dl * 0.125, gv))
    return {"band": _value(data[0:4]), "block": _value(data[4:8]),
            "iodi": _value(data[203:205]), "values": vals}


def pierce_point(lat: float, lon: float, az: float, el: float) -> Tuple[float, float, float]:
    """Ionospheric pierce point (lat, lon [°]) at 350 km and obliquity F_pp."""
    import math
    e, a = math.radians(el), math.radians(az)
    phi, lam = math.radians(lat), math.radians(lon)
    rr = R_E / (R_E + H_IONO) * math.cos(e)
    psi = math.pi / 2 - e - math.asin(rr)
    phi_p = math.asin(math.sin(phi) * math.cos(psi) + math.cos(phi) * math.sin(psi) * math.cos(a))
    lam_p = lam + math.asin(max(-1.0, min(1.0, math.sin(psi) * math.sin(a) / math.cos(phi_p))))
    lon_p = (math.degrees(lam_p) + 180.0) % 360.0 - 180.0
    return math.degrees(phi_p), lon_p, 1.0 / math.sqrt(1.0 - rr * rr)


def grid_interpolate(grid: Dict[Tuple[int, int], Tuple[float, int]], lat: float, lon: float
                     ) -> Optional[Tuple[float, float]]:
    """Vertical delay [m] and σ²_UIVE [m²] at a pierce point from the four
    (or three) surrounding grid points (DO-229 A.4.4.10; 5° cells within
    ±55°, 10° beyond, polar caps not handled). grid: (lat, lon) → (delay, GIVEI)."""
    import math
    if abs(lat) >= 75.0:
        return None
    step = 5 if -55.0 <= lat < 55.0 else 10
    if step == 5:
        la0 = int(math.floor(lat / 5.0)) * 5
    else:
        la0 = int(math.floor((lat - 5.0) / 10.0)) * 10 + 5
    lo0 = int(math.floor(lon / step)) * step
    x, y = (lon - lo0) / step, (lat - la0) / step
    lo1 = lo0 + step
    if lo1 >= 180:
        lo1 -= 360
    corners = {"ws": (la0, lo0), "wn": (la0 + step, lo0), "es": (la0, lo1), "en": (la0 + step, lo1)}
    have = {k: grid.get(v) for k, v in corners.items()}
    have = {k: v for k, v in have.items() if v is not None}
    if len(have) == 4:
        w = {"ws": (1 - x) * (1 - y), "wn": (1 - x) * y, "es": x * (1 - y), "en": x * y}
    elif len(have) == 3:
        # triangle: the missing corner decides the weights (DO-229 A.4.4.10.3)
        miss = ({"ws", "wn", "es", "en"} - set(have)).pop()
        if miss == "en":
            w = {"wn": y, "es": x}; w["ws"] = 1 - x - y
        elif miss == "wn":
            w = {"ws": 1 - x, "en": y}; w["es"] = 1 - w["ws"] - y
        elif miss == "es":
            w = {"ws": 1 - y, "en": x}; w["wn"] = 1 - w["ws"] - x
        else:
            w = {"wn": 1 - x, "es": 1 - y}; w["en"] = 1 - w["wn"] - w["es"]
        if min(w.values()) < 0:
            return None
    else:
        return None
    delay = sum(w[k] * have[k][0] for k in w)
    var = sum(w[k] * SIGMA2_GIVE[have[k][1]] for k in w)
    return delay, var


# ---------------------------------------------------------------------------
# collected corrections
# ---------------------------------------------------------------------------
class _Source:
    """Corrections of one SBAS satellite (each one sends a complete set with
    its own mask; providers differ, and one may be in test mode)."""

    def __init__(self):
        self.mask: Dict[int, List[int]] = {}            # IODP → PRNs in mask order
        self.fast: Dict[int, dict] = {}                 # prn → {prc, udrei, t, iodp}
        self.long: Dict[int, dict] = {}                 # prn → long-term correction + t
        self.last_mt0: Optional[float] = None
        self.igp_masks: Dict[int, Tuple[int, List[Tuple[int, int]]]] = {}   # band → (IODI, IGPs)
        self.grid: Dict[Tuple[int, int], Tuple[float, int, float]] = {}    # IGP → (delay, GIVEI, t)
        self.degradation: Dict[int, int] = {}           # prn → AI (type 7)
        self.t_lat = 0.0                                # system latency [s] (type 7)

    def add(self, mt: int, d: np.ndarray, t: float) -> None:
        if mt == 0:
            self.last_mt0 = t
        elif mt == 7:
            prns = self.mask.get(_value(d[4:6]))
            if prns is None:
                return
            self.t_lat = float(_value(d[0:4]))
            for n, prn in enumerate(prns[:51]):
                self.degradation[prn] = _value(d[8 + 4 * n:12 + 4 * n])
        elif mt == 18:
            band, iodi, pts = igp_mask(d)
            self.igp_masks[band] = (iodi, pts)
        elif mt == 26:
            v = iono_delays(d)
            m = self.igp_masks.get(v["band"])
            if m is None or m[0] != v["iodi"]:
                return
            for i, (delay, givei) in enumerate(v["values"]):
                n = 15 * v["block"] + i
                if n >= len(m[1]):
                    break
                if delay is None or givei >= 15:            # 15: not monitored
                    self.grid.pop(m[1][n], None)
                else:
                    self.grid[m[1][n]] = (delay, givei, t)
        elif mt == 1:
            prns, iodp = prn_mask(d)
            self.mask[iodp] = prns
        elif 2 <= mt <= 5:
            f = fast_corrections(mt, d)
            prns = self.mask.get(f["iodp"])
            if prns is None:
                return
            for j in range(13):
                n = f["first"] + j
                if n >= len(prns):
                    break
                if f["udrei"][j] < 14:                  # 14: not monitored, 15: do not use
                    self.fast[prns[n]] = {"prc": f["prc"][j], "udrei": f["udrei"][j], "t": t,
                                          "iodp": f["iodp"]}
                else:
                    self.fast.pop(prns[n], None)
        elif mt in (24, 25):
            halves = [d[106:212]] if mt == 24 else [d[0:106], d[106:212]]
            for h in halves:
                for c in long_term_half(h):
                    prns = self.mask.get(c["iodp"])
                    if prns is None or c["mask_no"] > len(prns):
                        continue
                    self.long[prns[c["mask_no"] - 1]] = dict(c, t=t)

    def test_mode(self, t: float) -> bool:
        return self.last_mt0 is not None and abs(t - self.last_mt0) <= 60

    def iono(self, lat: float, lon: float, az: float, el: float, t: float
             ) -> Optional[Tuple[float, float]]:
        """Slant ionospheric delay [m] and its σ² [m²] from this source's grid."""
        if not self.grid:
            return None
        plat, plon, fpp = pierce_point(lat, lon, az, el)
        live = {k: (v[0], v[1]) for k, v in self.grid.items() if abs(t - v[2]) <= IONO_TIMEOUT_S}
        r = grid_interpolate(live, plat, plon)
        if r is None:
            return None
        return fpp * r[0], fpp * fpp * r[1]


class Corrections:
    """State of the corrections from the messages of one or more SBAS
    satellites. `add(message, t)` takes messages in time order (t = GPS
    time of week of reception); `for_sat(prn, t, iode)` returns what applies:
    from the satellite with the newest fast correction that is not in test
    mode (type 0 within the last minute, unless use_test)."""

    def __init__(self, use_test: bool = False):
        self.use_test = use_test
        self.src: Dict[int, _Source] = {}
        self.counts: Dict[int, int] = {}

    def add(self, m: Message, t: float) -> None:
        if not m.crc_ok:
            return
        self.counts[m.mt] = self.counts.get(m.mt, 0) + 1
        self.src.setdefault(m.prn, _Source()).add(m.mt, m.data, t)

    # merged views (newest per satellite), for reports
    @property
    def mask(self) -> Dict[int, List[int]]:
        return {k: v for s in self.src.values() for k, v in s.mask.items()}

    @property
    def fast(self) -> Dict[int, dict]:
        out: Dict[int, dict] = {}
        for s in self.src.values():
            for p, f in s.fast.items():
                if p not in out or f["t"] > out[p]["t"]:
                    out[p] = f
        return out

    @property
    def long(self) -> Dict[int, dict]:
        out: Dict[int, dict] = {}
        for s in self.src.values():
            for p, f in s.long.items():
                if p not in out or f["t"] > out[p]["t"]:
                    out[p] = f
        return out

    def usable(self, t: float) -> bool:
        return any(s.mask and (self.use_test or not s.test_mode(t)) for s in self.src.values())

    def for_sat(self, prn: int, t: float, iode: Optional[int]) -> Optional[dict]:
        """{"prc": m, "dpos": (dx, dy, dz) m, "dclock": s, …} or None."""
        best = None
        for sid, s in self.src.items():
            if not s.mask or (s.test_mode(t) and not self.use_test):
                continue
            f = s.fast.get(prn)
            if f is None or abs(t - f["t"]) > FAST_TIMEOUT_S:
                continue
            if best is None or f["t"] > best[1]["t"]:
                best = (s, f, sid)
        if best is None:
            return None
        s, f, sid = best
        # fast correction degradation (type 7); without type 7 the largest factor
        ai = s.degradation.get(prn)
        a = FC_DEGRADATION[ai] if ai is not None else FC_DEGRADATION[-1]
        age = max(t - f["t"], 0.0) + s.t_lat
        out = {"prc": f["prc"], "dpos": (0.0, 0.0, 0.0), "dclock": 0.0,
               "udrei": f["udrei"], "long_term": False, "source": sid,
               "eps_fc": a * age * age / 2.0, "degradation_known": ai is not None}
        lt = s.long.get(prn)
        if lt is not None and abs(t - lt["t"]) <= LONG_TIMEOUT_S and \
                (iode is None or lt["iode"] == iode % 256):
            dt = 0.0 if lt["t0"] is None else t - lt["t0"]
            out["dpos"] = (lt["dx"] + lt["dvx"] * dt, lt["dy"] + lt["dvy"] * dt,
                           lt["dz"] + lt["dvz"] * dt)
            out["dclock"] = lt["daf0"] + lt["daf1"] * dt
            out["long_term"] = True
        return out

    def iono(self, lat: float, lon: float, az: float, el: float, t: float
             ) -> Optional[Tuple[float, float]]:
        """Slant ionospheric delay [m] and σ² [m²] from the EGNOS grid of a
        satellite not in test mode (the one with the newest grid data);
        None if the pierce point is not covered."""
        srcs = [s for s in self.src.values()
                if s.grid and (self.use_test or not s.test_mode(t))]
        srcs.sort(key=lambda s: -max(v[2] for v in s.grid.values()))
        for s in srcs:
            r = s.iono(lat, lon, az, el, t)
            if r is not None:
                return r
        return None

    def grid_points(self, t: float) -> int:
        return max((sum(abs(t - v[2]) <= IONO_TIMEOUT_S for v in s.grid.values())
                    for s in self.src.values()
                    if self.use_test or not s.test_mode(t)), default=0)

    def summary(self) -> str:
        if not self.counts:
            return "no SBAS messages"
        mts = ", ".join(f"{k}: {v}" for k, v in sorted(self.counts.items()))
        parts = []
        for sid, s in sorted(self.src.items()):
            if s.last_mt0 is not None:
                state = "test mode (type 0)" + (", used on request" if self.use_test else
                                                 " – not used")
            elif s.mask:
                state = f"corrections for {len(s.fast)} satellites" + \
                    (f", ionospheric grid {len(s.grid)} points" if s.grid else "")
            else:
                state = "no PRN mask yet"
            parts.append(f"S{sid}: {state}")
        return f"SBAS messages per type {{{mts}}}; " + "; ".join(parts)


# ---------------------------------------------------------------------------
# whole recording
# ---------------------------------------------------------------------------
def search(path: str, fmt: str = "int8", fs: float = 4e6, start_s: float = 1.0,
           doppler_center: float = 0.0, doppler_max: float = 6000.0,
           prns: Sequence[int] = PRNS, min_significance: float = 12.0):
    """Acquisition of the SBAS satellites (200 ms non-coherent; geostationary,
    so the Doppler is essentially the receiver's frequency offset)."""
    from . import acquisition as aq
    from .tracking import ChannelStart
    iq, *_ = aq.load_window(path, fmt, fs, 200, start_s * 1000)
    par = aq.AcqParams(fs=fs, ms=200, prns=list(prns), doppler_center=doppler_center,
                       doppler_max=doppler_max, doppler_step=50, threshold=1.0,
                       z_threshold=0.0)
    res = aq.acquire(iq, par, start_sample=int(start_s * fs))
    found = [c for c in res.channels if c.significance >= min_significance]
    return [ChannelStart(c.prn, c.doppler, start_s * fs + c.code_phase_samples, "sbas")
            for c in found], res


def decode_file(path: str, fmt: str = "int8", fs: float = 4e6,
                duration: Optional[float] = None, doppler_center: float = 0.0,
                progress=None) -> Tuple[List[SbasChannel], list]:
    """Search, track and decode all SBAS satellites of a recording.
    Returns (channels, tracks)."""
    from .tracking import TrackParams, track_channel
    starts, _ = search(path, fmt, fs, doppler_center=doppler_center)
    par = TrackParams(fs=fs, fmt=fmt, duration=duration)
    chans, tracks = [], []
    for s in starts:
        tr = track_channel(path, s, par)
        ch = decode_track(tr)
        if progress:
            progress(tr, ch)
        tracks.append(tr)
        chans.append(ch)
    return chans, tracks


# ---------------------------------------------------------------------------
# live operation
# ---------------------------------------------------------------------------
def search_iq(iq: np.ndarray, start: int, fs: float, prns: Sequence[int],
              center_hz: float, span_hz: float, min_significance: float = 12.0) -> dict:
    """SBAS search in a block of samples (runs in the search process):
    200 ms non-coherent around the receiver's frequency offset."""
    import time as _time
    from . import acquisition as aq
    t0 = _time.time()
    par = aq.AcqParams(fs=fs, ms=min(200, iq.size // aq.samples_per_ms(fs)), prns=list(prns),
                       doppler_center=center_hz, doppler_max=span_hz, doppler_step=50,
                       threshold=1.0, z_threshold=0.0)
    res = aq.acquire(iq, par, start_sample=start)
    found = [{"prn": c.prn, "doppler": float(c.doppler),
              "code_start": float(start + c.code_phase_samples), "cn0": float(c.cn0_dbhz)}
             for c in res.channels if c.significance >= min_significance]
    return {"found": found, "compute_time": _time.time() - t0, "system": "sbas"}


@dataclass
class _LiveChannel:
    tracker: SbasTracker
    seen: set = field(default_factory=set)        # samples of messages already taken
    parity: Optional[int] = None                  # absolute symbol parity of a pair start
    inv_g2: Optional[bool] = None
    messages: int = 0
    last_type: Optional[int] = None
    next_decode: int = 0


class LiveSbas:
    """SBAS in live operation: channels, message decoding every 2 s and the
    corrections. The live receiver calls advance() for every block, gives the
    search results to adopt(), and passes a function sample → GPS time of week
    to feed(); before the first position the messages wait."""

    WINDOW_SYMBOLS = 2000          # 4 s: every message lies whole in one window
    DECODE_EVERY_S = 2.0

    def __init__(self, fs: float, track_par: TrackParams, use_test: bool = False,
                 max_channels: int = 3, window_s: float = 36.0, report=None):
        self.fs = fs
        self.track_par = track_par
        self.max_channels = max_channels
        self.window_ms = int(window_s * 1000)
        self.corr = Corrections(use_test=use_test)
        self.channels: Dict[int, _LiveChannel] = {}
        self.lost: Dict[int, str] = {}
        self.waiting: List[Message] = []
        self.report = report or (lambda text: None)

    def free_prns(self) -> List[int]:
        return [p for p in PRNS if p not in self.channels]

    def adopt(self, res: dict, ring, end: int) -> None:
        from .tracking import ChannelStart
        new = []
        target = max(ring.begin, end - int(0.2 * self.fs))
        for f in res["found"]:
            if f["prn"] in self.channels or len(self.channels) >= self.max_channels:
                continue
            period = self.fs / 1000 / (1 + f["doppler"] / 1575.42e6)
            m = max(0, int(np.ceil((target - f["code_start"]) / period)))
            start = ChannelStart(f["prn"], f["doppler"], f["code_start"] + m * period, "sbas")
            v = SbasTracker(ring, start, self.track_par, window_ms=self.window_ms)
            v.advance(end)
            self.channels[f["prn"]] = _LiveChannel(v, next_decode=end + int(
                self.DECODE_EVERY_S * self.fs))
            self.lost.pop(f["prn"], None)
            new.append(f"S{f['prn']} ({f['cn0']:.0f} dB-Hz)")
        self.report(f"SBAS search done ({res['compute_time']:.1f} s): "
                    + (("new " + ", ".join(new)) if new else "no SBAS satellite"))

    def advance(self, end: int) -> None:
        for prn, ch in list(self.channels.items()):
            ch.tracker.advance(end)
            if not ch.tracker.active:
                self.lost[prn] = ch.tracker.status
                del self.channels[prn]
                self.report(f"S{prn}: {ch.tracker.status}")
                continue
            if end >= ch.next_decode:
                ch.next_decode = end + int(self.DECODE_EVERY_S * self.fs)
                self._decode(prn, ch)

    def _decode(self, prn: int, ch: _LiveChannel) -> None:
        tr = ch.tracker.track(copy=False)
        soft, k = soft_symbols(tr)
        if len(soft) < SYMBOLS_PER_MSG + 20:
            return
        soft, k = soft[-self.WINDOW_SYMBOLS:], k[-self.WINDOW_SYMBOLS:]
        samples = tr.data["sample"]
        # the pairing of symbols must be kept in absolute symbol numbers: the
        # window start moves by an odd number of symbols from time to time
        first = int(k[0] + tr.k0) // 2
        if ch.parity is not None:
            options = [((ch.parity - first) % 2, ch.inv_g2)]
        else:
            options = [(s, g) for s in (0, 1) for g in (False, True)]
        for shift, inv_g2 in options:
            bits, _ = viterbi_stream(soft[shift:], inv_g2)
            starts = find_messages(bits)
            if not starts:
                continue
            ch.parity, ch.inv_g2 = (first + shift) % 2, inv_g2
            for i, inv in starts:
                sym = shift + 2 * i
                sample = float(samples[k[sym]])
                key = int(round(sample / (0.002 * self.fs)))      # one key per symbol
                if key in ch.seen or key - 1 in ch.seen or key + 1 in ch.seen:
                    continue
                ch.seen.add(key)
                b = bits[i:i + MSG_BITS] ^ np.uint8(inv)
                m = Message(prn=prn, symbol=sym, sample=sample, bits=b,
                            mt=_value(b[8:14]), crc_ok=True)
                ch.messages += 1
                if ch.messages == 1:
                    self.report(f"S{prn}: first message (type {m.mt}, "
                                f"{NAMES.get(m.mt, '?')})")
                if m.mt == 0 and ch.last_type != 0:
                    self.report(f"S{prn}: type 0 – test mode, corrections of this "
                                f"satellite not used")
                ch.last_type = m.mt
                self.waiting.append(m)
            break
        if len(ch.seen) > 200:
            ch.seen = set(sorted(ch.seen)[-100:])

    def feed(self, gps_time_of_sample) -> None:
        """Hands the waiting messages over to the corrections, in time order
        (gps_time_of_sample(sample) → GPS second of week, or None)."""
        if not self.waiting:
            return
        if gps_time_of_sample(self.waiting[0].sample) is None:
            # no time yet: keep the newest messages only (corrections time out anyway)
            self.waiting = self.waiting[-60:]
            return
        for m in sorted(self.waiting, key=lambda m: m.sample):
            self.corr.add(m, gps_time_of_sample(m.sample))
        self.waiting = []

    def state(self, t: Optional[float]) -> dict:
        chans = []
        for prn, ch in sorted(self.channels.items()):
            d = ch.tracker.data
            n = ch.tracker.k - ch.tracker.k0
            cn0 = d["cn0"][:n]
            cn0 = cn0[np.isfinite(cn0)]
            src = self.corr.src.get(prn)
            if ch.tracker.bit_boundary is None:
                status = "symbol sync"
            elif not ch.messages:
                status = "searching messages"
            elif src is not None and t is not None and src.test_mode(t):
                status = "test mode (type 0)"
            elif src is not None and src.last_mt0 is not None and t is None:
                status = "test mode (type 0)"
            else:
                status = f"corrections for {len(src.fast)} satellites" if src and src.mask \
                    else "receiving"
            chans.append({"prn": prn, "cn0": float(cn0[-1]) if cn0.size else None,
                          "messages": ch.messages, "status": status})
        corrected = sorted(p for p in self.corr.fast
                           if t is not None and self.corr.for_sat(p, t, None) is not None)
        return {"channels": chans, "corrected": corrected, "lost": dict(self.lost),
                "summary": self.corr.summary()}


# ---------------------------------------------------------------------------
# integrity: protection levels (RTCA DO-229, appendix J, simplified)
# ---------------------------------------------------------------------------
# variance of the user differential range error per UDREI [m²]
SIGMA2_UDRE = (0.0520, 0.0924, 0.1444, 0.2830, 0.4678, 0.8315, 1.2992, 1.8709, 2.5465,
               3.3260, 5.1968, 20.7870, 230.9661, 2078.695)
K_H_NPA, K_H_PA, K_V_PA = 6.18, 6.0, 5.33       # en route / non-precision, precision approach
R_E, H_IONO = 6378136.3, 350000.0


def sigma2_iono_klobuchar(t_iono_m: float, el_deg: float, lat_deg: float) -> float:
    """σ² of the broadcast (Klobuchar) ionosphere [m²], used because the
    EGNOS grid is not applied: max((T/5)², (F_pp·τ_vert)²)."""
    import math
    f_pp = 1.0 / math.sqrt(1.0 - (R_E * math.cos(math.radians(el_deg)) / (R_E + H_IONO)) ** 2)
    lat = abs(lat_deg)
    tau = 9.0 if lat <= 20 else (4.5 if lat <= 55 else 6.0)
    return max((t_iono_m / 5.0) ** 2, (f_pp * tau) ** 2)


def sigma2_tropo(el_deg: float) -> float:
    import math
    s = math.sin(math.radians(el_deg))
    return (0.12 * 1.001 / math.sqrt(0.002001 + s * s)) ** 2


def sigma2_receiver(el_deg: float, cn0_dbhz: Optional[float], spacing_chips: float = 1.0,
                    bn_dll: float = 0.5) -> float:
    """Receiver noise from the DLL (early–late spacing d, bandwidth Bn,
    C/N0) plus the DO-229 multipath model 0.13 + 0.53·e^(−el/10°) m. The
    noise term is that of this receiver, not that of a certified one."""
    import math
    chip = 299792458.0 / 1.023e6
    cn0 = 10 ** ((cn0_dbhz if cn0_dbhz else 30.0) / 10)
    s_noise = chip * math.sqrt(bn_dll * spacing_chips / (2 * cn0))
    s_mp = 0.13 + 0.53 * math.exp(-el_deg / 10.0)
    return s_noise ** 2 + s_mp ** 2


def protection_levels(sats: Sequence[dict], lat_deg: float) -> Optional[dict]:
    """HPL/VPL from the geometry and the error budget of the satellites.

    sats: per satellite {"prn", "az", "el" [°], "udrei", "iono_m" (Klobuchar
    delay), "cn0"}. Weighted least squares in east/north/up + clock:
    D = (Gᵀ W G)⁻¹; HPL = K_H · d_major, VPL = K_V · d_U."""
    if len(sats) < 4:
        return None
    rows, w, budget = [], [], {}
    for s in sats:
        if s["udrei"] is None or s["udrei"] >= len(SIGMA2_UDRE):
            return None
        az, el = np.radians(s["az"]), np.radians(s["el"])
        rows.append([-np.cos(el) * np.sin(az), -np.cos(el) * np.cos(az), -np.sin(el), 1.0])
        parts = {"udre": (np.sqrt(SIGMA2_UDRE[s["udrei"]]) + s.get("eps_fc", 0.0)) ** 2,
                 "iono": s["iono_var"] if s.get("iono_var") is not None
                 else sigma2_iono_klobuchar(s["iono_m"], s["el"], lat_deg),
                 "tropo": sigma2_tropo(s["el"]),
                 "receiver": sigma2_receiver(s["el"], s.get("cn0"))}
        budget[s["prn"]] = {k: float(np.sqrt(v)) for k, v in parts.items()}
        w.append(1.0 / sum(parts.values()))
    g = np.array(rows)
    try:
        d = np.linalg.inv(g.T @ (np.array(w)[:, None] * g))
    except np.linalg.LinAlgError:
        return None
    de2, dn2, den, du2 = d[0, 0], d[1, 1], d[0, 1], d[2, 2]
    d_major = float(np.sqrt((de2 + dn2) / 2 + np.sqrt(((de2 - dn2) / 2) ** 2 + den ** 2)))
    d_u = float(np.sqrt(du2))
    return {"hpl": K_H_NPA * d_major, "hpl_pa": K_H_PA * d_major, "vpl": K_V_PA * d_u,
            "sigma_h": d_major, "sigma_u": d_u, "sats": [s["prn"] for s in sats],
            "sigma": budget}


def protection_for_solution(sol, corr: "Corrections", channels, iono: dict,
                            sample: Optional[float] = None) -> Optional[dict]:
    """Protection levels of a position solution over its GPS satellites that
    have an EGNOS correction (others – Galileo, uncorrected GPS – are not
    covered by EGNOS integrity and are left out of the bound)."""
    from . import position as po
    lat, lon, _ = sol.lla
    t = sol.t_gps
    cn0 = {k.prn: k.cn0_at(sample if sample is not None else sol.sample) for k in channels}
    ephs = {k.prn: k.eph for k in channels}
    sats, left, grid_used = [], [], []
    for prn in sol.sats:
        if po.is_galileo(prn) or prn not in sol.az_el:
            left.append(prn)
            continue
        eph = ephs.get(prn, {})
        c = corr.for_sat(prn, t, eph.get("iode"))
        if c is None:
            left.append(prn)
            continue
        az, el = sol.az_el[prn]
        iono_m = po.C * po.klobuchar(iono, lat, lon, az, el, t % 86400)
        g = corr.iono(lat, lon, az, el, t)
        sats.append({"prn": prn, "az": az, "el": el, "udrei": c["udrei"], "iono_m": iono_m,
                     "iono_var": None if g is None else g[1], "eps_fc": c.get("eps_fc", 0.0),
                     "cn0": cn0.get(prn)})
        if g is not None:
            grid_used.append(prn)
    pl = protection_levels(sats, lat)
    if pl is None:
        return {"available": False, "left_out": left,
                "reason": f"only {len(sats)} GPS satellites with EGNOS corrections"
                if len(sats) < 4 else "geometry"}
    return dict(pl, available=True, left_out=left, grid=grid_used)


def integrity_summary(solutions) -> Optional[dict]:
    """Protection levels over a run: availability, median and maximum HPL/VPL,
    and how often the deviation from the mean position exceeded them (the
    mean stands in for the unknown true position)."""
    from . import position as po
    with_pl = [s for s in solutions if s.integrity is not None]
    if not with_pl:
        return None
    ok = [s for s in with_pl if s.integrity.get("available")]
    out = {"epochs": len(with_pl), "available": len(ok)}
    if not ok:
        out["reason"] = with_pl[-1].integrity.get("reason", "")
        return out
    x = np.array([s.ecef for s in solutions])
    m = x.mean(axis=0)
    lat, lon, _ = po.ecef_to_lla(m)
    r = po.enu_matrix(lat, lon)
    exceed_h = exceed_v = 0
    hpl = np.array([s.integrity["hpl"] for s in ok])
    vpl = np.array([s.integrity["vpl"] for s in ok])
    for s in ok:
        d = r @ (s.ecef - m)
        exceed_h += float(np.hypot(d[0], d[1])) > s.integrity["hpl"]
        exceed_v += abs(float(d[2])) > s.integrity["vpl"]
    out.update(hpl_median=float(np.median(hpl)), hpl_max=float(hpl.max()),
               vpl_median=float(np.median(vpl)), vpl_max=float(vpl.max()),
               exceed_h=int(exceed_h), exceed_v=int(exceed_v),
               left_out=sorted({p for s in ok for p in s.integrity["left_out"]}),
               grid_share=float(np.mean([len(s.integrity.get("grid", [])) /
                                         max(len(s.integrity["sats"]), 1) for s in ok])),
               sigma=ok[len(ok) // 2].integrity["sigma"])
    return out
