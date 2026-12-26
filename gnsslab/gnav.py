"""Stage 9: GLONASS navigation message (L1OF) – strings, Hamming code,
ephemeris, time and orbit.

Source: GLONASS ICD Edition 5.1 (2008), sections 3.3.2, 4 and appendix 3.

Structure (4.3). Superframe 2.5 min = 5 frames of 30 s; frame = 15 strings
of 2 s. A string carries 85 bits in 1.7 s (bit 85 first, an idle 0; bits
84…9 data, MSB first; bits 8…1 Hamming check bits), then the 0.3-s time
mark (30 chips of 10 ms, 111110001101110101000010010110). The trailing edge
of the time mark falls on an even second of the satellite's time scale, so
the first bit of every string starts on an even second.

Coding (3.3.2.2). The bits are sent in relative (differential) code,
d_t = b_t ⊕ d_(t−1), and every 20-ms bit is added modulo 2 to the 100-Hz
meander (10 ms + 10 ms). The decoder works on 10-ms symbols: it finds the
time marks by correlation, takes each bit from the difference of its two
halves (removes the meander) and the data from neighbouring bits (removes
the relative code – and with it the sign ambiguity of the carrier loop).

Words (tables 4.5, 4.6, 4.9, 4.11): bit positions within the string as in
the ICD (85…1). Signed words are sign and magnitude (MSB = sign, 1 = −),
not two's complement.

Strings 1–4: immediate data of the transmitting satellite – state vector
in PZ-90.02 at tb (position, velocity, lunar-solar acceleration), clock
τn, γn, health Bn/ln, day NT, slot n. String 5: NA, τc, N4, τGPS.
Strings 6–15: almanac (not used here).

Times. GLONASS time = UTC(SU) + 3 h, with the same leap seconds as UTC, so
GPS time = GLONASS time − 3 h + (GPS − UTC). Days are counted within the
four-year interval N4 (1 = 1996–1999), NT = 1 on 1 January of its leap year.
"""

from __future__ import annotations

import datetime as dt
import math
from dataclasses import dataclass, field
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np

from . import glonass as glo

STRING_BITS = 85
STRING_SYMBOLS = 200               # 10-ms symbols per 2-s string (170 data + 30 time mark)
DATA_SYMBOLS = 170
FRAME_STRINGS = 15
WEEK_S = 604800.0
GPS_EPOCH = dt.datetime(1980, 1, 6)
MSK_S = 3 * 3600.0                 # GLONASS time − UTC(SU)
EPH_VALID_S = 15 * 60.0            # the state vector is good for ±15 min around tb

# PZ-90.02 (ICD table 3.2, A.3.1.2)
MU = 398600.4418e9
AE = 6378136.0
J2 = 1082625.75e-9
OMEGA_E = 7.292115e-5

# --------------------------------------------------------------------------- Hamming (4.7)
def _rng(*spans):
    out = []
    for s in spans:
        out += list(range(s[0], s[1] + 1)) if isinstance(s, tuple) else [s]
    return out


_CHECK = [
    [9, 10, 12, 13, 15, 17, 19, 20, 22, 24, 26, 28, 30, 32, 34, 35, 37, 39, 41, 43, 45, 47,
     49, 51, 53, 55, 57, 59, 61, 63, 65, 66, 68, 70, 72, 74, 76, 78, 80, 82, 84],
    [9, 11, 12, 14, 15, 18, 19, 21, 22, 25, 26, 29, 30, 33, 34, 36, 37, 40, 41, 44, 45, 48,
     49, 52, 53, 56, 57, 60, 61, 64, 65, 67, 68, 71, 72, 75, 76, 79, 80, 83, 84],
    _rng((10, 12), (16, 19), (23, 26), (31, 34), (38, 41), (46, 49), (54, 57), (62, 65),
         (69, 72), (77, 80), 85),
    _rng((13, 19), (27, 34), (42, 49), (58, 65), (73, 80)),
    _rng((20, 34), (50, 65), (81, 85)),
    _rng((35, 65)),
    _rng((66, 85)),
]


def hamming_bits(b: np.ndarray) -> np.ndarray:
    """Check bits β1…β7, β8 for a string b (index = bit position 1…85, data in 9…85)."""
    beta = np.zeros(9, dtype=np.int8)
    for k, pos in enumerate(_CHECK, 1):
        beta[k] = int(b[pos].sum()) & 1
    beta[8] = (int(beta[1:8].sum()) + int(b[9:86].sum())) & 1
    return beta


def hamming_check(b: np.ndarray) -> Tuple[bool, int]:
    """ICD 4.7: (usable, corrected bit position or 0). b is changed in place
    when one bit is corrected."""
    c = [(int(b[k]) + int(b[pos].sum())) & 1 for k, pos in enumerate(_CHECK, 1)]
    cs = (int(b[1:9].sum()) + int(b[9:86].sum())) & 1
    n1 = sum(c)
    if (n1 == 0 and cs == 0) or (n1 == 1 and cs == 1):
        return True, 0
    if n1 >= 2 and cs == 1:
        syn = sum(ci << i for i, ci in enumerate(c))
        k = max(i + 1 for i, ci in enumerate(c) if ci)
        icor = syn + 8 - k
        if icor <= 85:
            b[icor] ^= 1
            return True, icor
    return False, 0


# --------------------------------------------------------------------------- words
# (name, string, first (MSB) bit, last bit, signed, scale); string None = every string
WORDS = [
    ("m", None, 84, 81, False, 1),
    # string 1
    ("p1", 1, 78, 77, False, 1), ("tk_h", 1, 76, 72, False, 1), ("tk_m", 1, 71, 66, False, 1),
    ("tk_s", 1, 65, 65, False, 30), ("vx", 1, 64, 41, True, 2.0 ** -20 * 1e3),
    ("ax", 1, 40, 36, True, 2.0 ** -30 * 1e3), ("x", 1, 35, 9, True, 2.0 ** -11 * 1e3),
    # string 2
    ("bn", 2, 80, 78, False, 1), ("p2", 2, 77, 77, False, 1), ("tb", 2, 76, 70, False, 900),
    ("vy", 2, 64, 41, True, 2.0 ** -20 * 1e3), ("ay", 2, 40, 36, True, 2.0 ** -30 * 1e3),
    ("y", 2, 35, 9, True, 2.0 ** -11 * 1e3),
    # string 3
    ("p3", 3, 80, 80, False, 1), ("gamma", 3, 79, 69, True, 2.0 ** -40),
    ("p", 3, 67, 66, False, 1), ("ln", 3, 65, 65, False, 1),
    ("vz", 3, 64, 41, True, 2.0 ** -20 * 1e3), ("az", 3, 40, 36, True, 2.0 ** -30 * 1e3),
    ("z", 3, 35, 9, True, 2.0 ** -11 * 1e3),
    # string 4
    ("tau", 4, 80, 59, True, 2.0 ** -30), ("dtau", 4, 58, 54, True, 2.0 ** -30),
    ("en", 4, 53, 49, False, 1), ("p4", 4, 34, 34, False, 1), ("ft", 4, 33, 30, False, 1),
    ("nt", 4, 26, 16, False, 1), ("n", 4, 15, 11, False, 1), ("mtype", 4, 10, 9, False, 1),
    # string 5
    ("na", 5, 80, 70, False, 1), ("tau_c", 5, 69, 38, True, 2.0 ** -31),
    ("n4", 5, 36, 32, False, 1), ("tau_gps", 5, 31, 10, True, 2.0 ** -30),
    ("ln5", 5, 9, 9, False, 1),
]


# almanac (table 4.11): even strings 6–14 and odd strings 7–15 of a frame, one
# satellite per pair; angles in semicircles
ALM_EVEN = [
    ("cn_a", 80, 80, False, 1), ("mn_a", 79, 78, False, 1), ("n_a", 77, 73, False, 1),
    ("tau_a", 72, 63, True, 2.0 ** -18), ("lam", 62, 42, True, 2.0 ** -20),
    ("di", 41, 24, True, 2.0 ** -20), ("ecc", 23, 9, False, 2.0 ** -20),
]
ALM_ODD = [
    ("omega", 80, 65, True, 2.0 ** -15), ("t_lam", 64, 44, False, 2.0 ** -5),
    ("dT", 43, 22, True, 2.0 ** -9), ("dTdot", 21, 15, True, 2.0 ** -14),
    ("h_a", 14, 10, False, 1), ("ln_a", 9, 9, False, 1),
]


def words_of(m: int) -> list:
    out = [w for w in WORDS if w[1] == m or (w[1] is None and 1 <= m <= 15)]
    if 6 <= m <= 15:
        out += [(n, m, hi, lo, sg, sc) for n, hi, lo, sg, sc in
                (ALM_EVEN if m % 2 == 0 else ALM_ODD)]
    return out


def read_word(b: np.ndarray, hi: int, lo: int, signed: bool, scale: float) -> float:
    v = 0
    for p in range(hi, lo - 1, -1):
        v = v << 1 | int(b[p])
    if signed:
        n = hi - lo + 1
        mag = v & ((1 << (n - 1)) - 1)
        v = -mag if v >> (n - 1) else mag
    return v * scale if scale != 1 else v


def write_word(b: np.ndarray, value: float, hi: int, lo: int, signed: bool, scale: float):
    n = hi - lo + 1
    v = int(round(value / scale))
    if signed:
        mag = min(abs(v), (1 << (n - 1)) - 1)
        v = (1 << (n - 1) | mag) if v < 0 else mag
    else:
        v = min(max(v, 0), (1 << n) - 1)
    for i, p in enumerate(range(hi, lo - 1, -1)):
        b[p] = v >> (n - 1 - i) & 1


def string_fields(b: np.ndarray) -> Dict[str, float]:
    m = int(read_word(b, 84, 81, False, 1))
    return {w[0]: read_word(b, w[2], w[3], w[4], w[5]) for w in words_of(m)}


# --------------------------------------------------------------------------- time
def day_date(n4: int, nt: int) -> dt.date:
    """Calendar date of day NT in the four-year interval N4 (A.3.1.3)."""
    return dt.date(1996 + 4 * (int(n4) - 1), 1, 1) + dt.timedelta(days=int(nt) - 1)


def glonass_to_gps(date: dt.date, tod: float, leap_s: int) -> Tuple[int, float]:
    """GLONASS date and time of day [s] → (GPS week, second of week)."""
    t = dt.datetime(date.year, date.month, date.day) - GPS_EPOCH
    s = t.days * 86400.0 + tod - MSK_S + leap_s
    week = int(s // WEEK_S)
    return week, s - week * WEEK_S


def gps_to_glonass(week: int, sow: float, leap_s: int) -> Tuple[dt.date, float, int, int]:
    """GPS time → (GLONASS date, time of day, N4, NT)."""
    s = week * WEEK_S + sow - leap_s + MSK_S
    days = int(s // 86400)
    date = (GPS_EPOCH + dt.timedelta(days=days)).date()
    n4 = (date.year - 1996) // 4 + 1
    nt = (date - dt.date(1996 + 4 * (n4 - 1), 1, 1)).days + 1
    return date, s - days * 86400.0, n4, nt


# --------------------------------------------------------------------------- symbols → strings
@dataclass
class GloString:
    symbol: int                    # index of the first data symbol (10 ms) in the stream
    period: int                    # code period of that symbol
    sample: float
    m: int                         # string number 1–15
    ok: bool                       # Hamming check passed
    corrected: int                 # corrected bit position (0 = none)
    fields: Dict[str, float]


def symbols_from_track(tr) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """10-ms symbols with the meander put back (raw transmitted chips), their
    first code period and sample; only periods in PLL mode count."""
    from .tracking import MODE_PLL
    d = tr.data
    n = len(d["ip"])
    if tr.bit_boundary is None or n < 20:
        e = np.zeros(0)
        return e, e.astype(np.int64), e
    pll = d["mode"] == MODE_PLL
    first = int(np.argmax(pll)) if pll.any() else n
    k0 = first + ((tr.bit_boundary - first) % 20)          # a bit start
    ns = (n - k0) // 10
    sl = slice(k0, k0 + ns * 10)
    ip = d["ip"][sl].astype(np.float64).reshape(ns, 10).sum(axis=1)
    ok = pll[sl].reshape(ns, 10).all(axis=1)
    meander = np.where(np.arange(ns) % 2 == 0, 1.0, -1.0)  # wiped by the tracker
    per = k0 + 10 * np.arange(ns)
    return np.where(ok, ip * meander, 0.0), per, d["sample"][per].astype(np.float64)


FIRST_BIT = STRING_BITS - 1       # first data bit after the idle chip
# Two wrong symbols often cancel each other in the Hamming check. The second weakest bit of
# a string must therefore have this share of the median amplitude: false strings drop from
# up to 9.5 % to below 0.1 % (simulation). Real strings at 30 dB-Hz: 0.37 and more.
MIN_BIT = 0.3


def find_strings(sym: np.ndarray, periods: np.ndarray, samples: np.ndarray) -> List[GloString]:
    """Time marks by correlation, then the 85 bits before each one."""
    tm = (1.0 - 2.0 * glo.TIME_MARK).astype(np.float64)
    if len(sym) < STRING_SYMBOLS + 30:
        return []
    amp = np.abs(sym)
    corr = np.correlate(sym, tm, mode="valid")              # corr[j] ↔ mark starting at j
    norm = np.convolve(amp, np.ones(30), mode="valid")
    hit = np.abs(corr) > 0.7 * np.maximum(norm, 1e-12)
    out = []
    for j in np.flatnonzero(hit):
        start = int(j) - DATA_SYMBOLS                       # data of this string
        if start < 0:
            continue
        s = sym[start:start + DATA_SYMBOLS]
        if not np.all(s != 0):
            continue
        d_soft = s[0::2] - s[1::2]                          # remove the meander
        d = (d_soft < 0).astype(np.int8)                    # relative code, transmit order
        b = np.zeros(STRING_BITS + 1, dtype=np.int8)        # index = bit position
        for t in range(1, STRING_BITS):
            b[STRING_BITS - t] = d[t] ^ d[t - 1]
        ok, fixed = hamming_check(b)
        if fixed not in (0, FIRST_BIT):
            # The relative code turns every wrong symbol into two wrong neighbouring bits. A
            # single wrong bit exists only at the first one (or after a half-cycle slip);
            # elsewhere more are wrong and the "correction" makes a false string (a G2 orbit
            # of 36 782 km radius in the recording of 26 Dec 2026).
            continue
        if ok and np.partition(np.abs(d_soft), 1)[1] < MIN_BIT * np.median(np.abs(d_soft)):
            continue                                        # two doubtful bits: see MIN_BIT
        f = string_fields(b) if ok else {}
        m = int(f.get("m", 0))
        if not ok or not 1 <= m <= FRAME_STRINGS:
            continue
        out.append(GloString(start, int(periods[start]), float(samples[start]), m, ok, fixed, f))
    # consistency: the string number advances by one per 2 s
    if len(out) > 1:
        def key(s):
            return (s.m - 1 - s.symbol // STRING_SYMBOLS) % FRAME_STRINGS
        best = max({key(s) for s in out}, key=lambda v: sum(key(s) == v for s in out))
        out = [s for s in out if key(s) == best and s.symbol % STRING_SYMBOLS ==
               out[0].symbol % STRING_SYMBOLS]
    return out


# --------------------------------------------------------------------------- channel
@dataclass
class GloChannel:
    """Result of stage 3 for one GLONASS FDMA channel."""
    prn: int                       # channel id (k + 8)
    bits: int = 0
    strings: List[GloString] = field(default_factory=list)
    ephemeris: Optional[dict] = None
    week: Optional[int] = None
    note: str = ""
    system: str = "glonass"
    leap_s: int = 18
    iono = None
    utc = None
    almanac: Dict[int, dict] = field(default_factory=dict)   # by slot 1–24
    tau_c: Optional[float] = None      # GLONASS time − UTC(SU) (string 5) [s]
    tau_gps: Optional[float] = None    # fractional GPS − GLONASS time (string 5) [s]

    @property
    def subframes(self):
        return self.strings

    def time_mark(self) -> Optional[dict]:
        """Code period ↔ GPS second of week at the start of a string."""
        if self._t0 is None:
            return None
        s = self.strings[0]
        return {"sample": s.sample, "tow_s": self._t0, "period": s.period}

    _t0: Optional[float] = None

    def as_dict(self) -> dict:
        return {"prn": self.prn, "system": self.system, "channel": glo.channel_of(self.prn),
                "bits": self.bits, "strings": [{"period": s.period, "m": s.m,
                                                "corrected": s.corrected} for s in self.strings],
                "week": self.week, "time_mark": self.time_mark(),
                "ephemeris": self.ephemeris, "note": self.note}


def orbit_plausible(e: dict) -> bool:
    """All GLONASS satellites fly on near-circular orbits of 25 510 km radius: radius
    and inertial speed of the state vector must fit."""
    r = np.array([e["x"], e["y"], e["z"]])
    v = np.array([e["vx"] - OMEGA_E * e["y"], e["vy"] + OMEGA_E * e["x"], e["vz"]])
    return bool(abs(np.linalg.norm(r) - 25.51e6) < 400e3 and abs(np.linalg.norm(v) - 3953.0) < 100.0)


def assemble(ch: GloChannel) -> None:
    """Ephemeris from strings 1–4 (+5) of one frame and the time of the strings."""
    by_sym = {s.symbol: s for s in ch.strings}
    st = ch.strings
    n4 = next((s.fields["n4"] for s in st if s.m == 5), None)
    tod0 = None
    for s in st:
        if s.m == 1:                                         # tk: start of the frame
            tk = s.fields["tk_h"] * 3600 + s.fields["tk_m"] * 60 + s.fields["tk_s"]
            tod0 = tk - (s.symbol - st[0].symbol) / 100.0   # time of day of strings[0]
            break
    nt = next((s.fields["nt"] for s in st if s.m == 4), None)
    for s in st:
        if s.m != 1:
            continue
        need = [by_sym.get(s.symbol + k * STRING_SYMBOLS) for k in range(4)]
        if any(q is None for q in need) or [q.m for q in need] != [1, 2, 3, 4]:
            continue
        f = {}
        for q in need:
            f.update(q.fields)
        if n4 is None:
            break
        tb_tod = f["tb"]
        date = day_date(n4, f["nt"])
        week, toe = glonass_to_gps(date, tb_tod, ch.leap_s)
        e = {k: float(f[k]) for k in ("x", "y", "z", "vx", "vy", "vz", "ax", "ay", "az",
                                      "tau", "gamma", "dtau")}
        e.update(toe=toe, toc=toe, week=week, tb=tb_tod, nt=int(f["nt"]), n4=int(n4),
                 slot=int(f["n"]), channel=glo.channel_of(ch.prn), en=int(f["en"]),
                 ft=int(f["ft"]), health=int(f["bn"]) >> 2 | int(f["ln"]),
                 iode=int(tb_tod // 900), system=ch.system, prn=ch.prn, tgd=0.0)
        if not orbit_plausible(e):                           # wrong bits despite the check
            continue
        ch.ephemeris = e
        ch.week = week
    if tod0 is not None and n4 is not None and nt is not None:
        date = day_date(n4, nt)
        # strings[0] may belong to the day before tk's day only across midnight
        week, sow = glonass_to_gps(date, tod0, ch.leap_s)
        ch._t0 = sow
        ch.week = ch.week if ch.week is not None else week
    s5 = next((s for s in st if s.m == 5), None)
    if s5 is not None:
        ch.tau_c, ch.tau_gps = s5.fields["tau_c"], s5.fields["tau_gps"]
    if n4 is not None:
        ch.almanac = almanac_from(st, int(n4), ch.leap_s)
    if not st:
        ch.note = f"no string found in {ch.bits} symbols"
    elif ch.ephemeris is None:
        ch.note = f"strings {sorted({s.m for s in st})} – no complete set 1–4 (+5)"
    else:
        e = ch.ephemeris
        ch.note = f"ephemeris complete (slot {e['slot']}, tb {e['tb'] / 60:.0f} min)"
    if ch.almanac:
        ch.note += f", almanac of {len(ch.almanac)} satellite(s)"


# --------------------------------------------------------------------------- almanac
T_MEAN = 43200.0                   # mean draconic period [s]
I_MEAN = math.radians(63.0)        # mean inclination of the almanac


def channel_from_h(h: int) -> int:
    """Frequency channel from the almanac word HnA (table 4.10: 25…31 = −7…−1)."""
    return h - 32 if h >= 25 else h


def almanac_plausible(a: dict) -> bool:
    """Do period and inclination fit a GLONASS orbit? All satellites fly at 11 h 15 min 44 s and
    64.8°. On 26 Dec 2026 a wrong string gave slot 15 a period 76 min longer and 51° – 23 other
    almanacs of that day were within 0.5 s and 1.1°."""
    return abs(a["dT"] + 2656.0) <= 100.0 and abs(a["di"] - math.radians(1.8)) <= math.radians(5) \
        and a["e"] <= 0.03


def almanac_from(strings: Sequence[GloString], n4: int, leap_s: int = 18) -> Dict[int, dict]:
    """Almanacs from the string pairs (6,7) … (14,15) of each frame. Frame f of
    the superframe carries slots 5(f − 1) + 1 … 5f (table 4.1); frame 5 has only
    four, its strings 14/15 carry B1, B2, KP. The slot must fit the pair's
    position, otherwise the pair is not used."""
    by_sym = {s.symbol: s for s in strings}
    pairs = []
    for s in strings:
        if 6 <= s.m <= 14 and s.m % 2 == 0:
            o = by_sym.get(s.symbol + STRING_SYMBOLS)
            if o is not None and o.m == s.m + 1:
                frame = s.symbol - (s.m - 1) * STRING_SYMBOLS
                pairs.append((frame, (s.m - 6) // 2, s.fields, o.fields))
    frame_no = {}                          # frame start → frame number 1–5
    for frame, p, ev, _od in pairs:
        n = int(ev["n_a"])
        if p < 4 and 1 <= n <= 24 and (n - 1) % 5 == p:
            frame_no.setdefault(frame, (n - 1) // 5 + 1)
    out = {}
    for frame, p, ev, od in pairs:
        n = int(ev["n_a"])
        if not (1 <= n <= 24 and (n - 1) % 5 == p) or (p == 4 and frame_no.get(frame) == 5):
            continue
        if frame_no.get(frame, (n - 1) // 5 + 1) != (n - 1) // 5 + 1:
            continue
        h = int(od["h_a"])
        if 7 <= h <= 24 or abs(od["dT"]) > 3600 or ev["ecc"] > 0.03:
            continue
        a = {"system": "glonass", "slot": n, "channel": channel_from_h(h), "na": None,
             "n4": n4, "lam": ev["lam"] * math.pi, "t_lam": od["t_lam"],
             "di": ev["di"] * math.pi, "dT": od["dT"], "dTdot": od["dTdot"], "e": ev["ecc"],
             "omega": od["omega"] * math.pi, "tau": ev["tau_a"], "health": 1 - int(ev["cn_a"]),
             "type": int(ev["mn_a"]), "source": "glonass strings 6–15"}
        if almanac_plausible(a):
            out[n] = a
    na = next((s.fields["na"] for s in strings if s.m == 5), None)
    for a in out.values():
        a["na"] = int(na) if na is not None else None
        if a["na"]:
            wk, sow = glonass_to_gps(day_date(n4, a["na"]), a["t_lam"], leap_s)
            a["week"], a["toa"] = wk, sow             # GPS time of the node passage
    return {n: a for n, a in out.items() if a.get("week") is not None}


def almanac_position(alm: dict, t_gps: float) -> np.ndarray:
    """ECEF position [m] (PZ-90) from a GLONASS almanac at GPS time t_gps
    (s since the GPS epoch), after ICD A.3.2.2 but without the periodic J2
    terms: node passage and node longitude of the current revolution (with
    ΔT, ΔṪ and the secular node drift), then Kepler motion from the node.
    Good to some ten kilometres – enough for elevations."""
    t_dr = T_MEAN + alm["dT"]
    inc = I_MEAN + alm["di"]
    e = alm["e"]
    a = (t_dr / (2 * math.pi)) ** (2.0 / 3.0) * MU ** (1.0 / 3.0)
    n = 2 * math.pi / t_dr
    om_dot = -1.5 * J2 * n * (AE / a) ** 2 * math.cos(inc) / (1 - e * e) ** 2
    t_star = t_gps - (alm["week"] * WEEK_S + alm["toa"])  # since the first node passage
    w = math.floor(t_star / t_dr)
    t_node = t_dr * w + alm["dTdot"] * w * w            # start of this revolution
    dt = t_star - t_node
    lon_node = alm["lam"] + (om_dot - OMEGA_E) * (t_node + dt)
    om = alm["omega"]
    nu0 = -om                                           # at the node u = 0
    e0 = 2 * math.atan(math.sqrt((1 - e) / (1 + e)) * math.tan(nu0 / 2))
    m = e0 - e * math.sin(e0) + n * dt
    ek = m
    for _ in range(8):
        ek -= (ek - e * math.sin(ek) - m) / (1 - e * math.cos(ek))
    nu = math.atan2(math.sqrt(1 - e * e) * math.sin(ek), math.cos(ek) - e)
    u = nu + om
    r = a * (1 - e * math.cos(ek))
    x, y = r * math.cos(u), r * math.sin(u)
    ci, si = math.cos(inc), math.sin(inc)
    co, so = math.cos(lon_node), math.sin(lon_node)
    return np.array([x * co - y * ci * so, x * so + y * ci * co, y * si])


def decode_track(tr, leap_s: int = 18) -> GloChannel:
    sym, per, smp = symbols_from_track(tr)
    ch = GloChannel(prn=tr.prn, bits=len(sym), leap_s=leap_s,
                    system="g2" if getattr(tr, "system", "") == "g2" else "glonass")
    ch.strings = find_strings(sym, per, smp)
    assemble(ch)
    return ch


def decode(tracks, leap_s: int = 18) -> List[GloChannel]:
    return [decode_track(tr, leap_s) for tr in tracks]


# --------------------------------------------------------------------------- orbit and clock
def _deriv(s: np.ndarray, acc: np.ndarray) -> np.ndarray:
    """Equations of motion in PZ-90.02 (ICD A.3.1.2, with the signs of A.3.1.1:
    −2ωVx in y and (3 − 5z²/r²) in z)."""
    x, y, z, vx, vy, vz = s
    r2 = x * x + y * y + z * z
    r = math.sqrt(r2)
    m = MU / (r2 * r)
    j = 1.5 * J2 * MU * AE * AE / (r2 * r2 * r)
    zz = 5.0 * z * z / r2
    w2 = OMEGA_E * OMEGA_E
    return np.array([vx, vy, vz,
                     -m * x - j * x * (1 - zz) + w2 * x + 2 * OMEGA_E * vy + acc[0],
                     -m * y - j * y * (1 - zz) + w2 * y - 2 * OMEGA_E * vx + acc[1],
                     -m * z - j * z * (3 - zz) + acc[2]])


def _time_diff(t: float, t0: float) -> float:
    d = (t - t0) % WEEK_S
    return d - WEEK_S if d > WEEK_S / 2 else d


def state_at(eph: dict, t: float, step: float = 60.0) -> np.ndarray:
    """State (x, y, z, vx, vy, vz) [m, m/s] at GPS second of week t, 4th-order
    Runge-Kutta from tb (the lunar-solar acceleration is constant)."""
    s = np.array([eph[k] for k in ("x", "y", "z", "vx", "vy", "vz")], dtype=np.float64)
    acc = np.array([eph["ax"], eph["ay"], eph["az"]])
    tau = _time_diff(t, eph["toe"])
    n = max(1, int(math.ceil(abs(tau) / step)))
    h = tau / n
    for _ in range(n):
        k1 = _deriv(s, acc)
        k2 = _deriv(s + 0.5 * h * k1, acc)
        k3 = _deriv(s + 0.5 * h * k2, acc)
        k4 = _deriv(s + h * k3, acc)
        s = s + h / 6.0 * (k1 + 2 * k2 + 2 * k3 + k4)
    return s


def satellite_position(eph: dict, t: float) -> np.ndarray:
    return state_at(eph, t)[:3]


def clock_correction(eph: dict, t: float) -> float:
    """Δt_SV [s] in the GPS convention t = t_SV − Δt_SV: GLONASS time =
    t_SV + τn − γn·(t_SV − tb) (3.3.3), so Δt_SV = −τn + γn·(t − tb).
    On G2 (stage 21) the signal leaves the satellite Δτn later than on L1 (4.4).
    τc and τGPS are left to the receiver clock (GLONASS-only solution)."""
    late = eph.get("dtau", 0.0) if eph.get("system") == "g2" else 0.0
    return -eph["tau"] - late + eph["gamma"] * _time_diff(t, eph["toe"])


# --------------------------------------------------------------------------- encoder (tests)
# frequency channels of the 24 slots (antipodal satellites share a channel)
SLOT_CHANNEL = {1: 1, 2: -4, 3: 5, 4: 6, 5: 1, 6: -4, 7: 5, 8: 6, 9: -2, 10: -7, 11: 0,
                12: -1, 13: -2, 14: -7, 15: 0, 16: -1, 17: 4, 18: -3, 19: 3, 20: 2, 21: 4,
                22: -3, 23: 3, 24: 2}


def example_ephemeris(slot: int, tb_tod: float, week: int, toe: float) -> dict:
    """Plausible state vector for slot 1–24 at tb (GPS week/second toe): circular
    orbit, 19 100 km, 64.8°, planes 120° apart, 45° between slots and 15° between
    planes (ICD 5.1)."""
    a = 25510e3
    inc = math.radians(64.8)
    plane = (slot - 1) // 8
    t_abs = week * WEEK_S + toe
    om = math.radians(120.0 * plane) - OMEGA_E * t_abs           # node in the rotating frame
    u = math.radians(45.0 * ((slot - 1) % 8) + 15.0 * plane) + \
        (math.sqrt(MU / a ** 3) * t_abs) % (2 * math.pi)
    r = np.array([math.cos(u), math.sin(u), 0.0]) * a
    v = np.array([-math.sin(u), math.cos(u), 0.0]) * math.sqrt(MU / a)
    ri = np.array([[1, 0, 0], [0, math.cos(inc), -math.sin(inc)], [0, math.sin(inc), math.cos(inc)]])
    rz = np.array([[math.cos(om), -math.sin(om), 0], [math.sin(om), math.cos(om), 0], [0, 0, 1]])
    pos = rz @ ri @ r
    vel = rz @ ri @ v - np.cross([0.0, 0.0, OMEGA_E], pos)       # velocity in the rotating frame
    k = SLOT_CHANNEL[slot]
    return {"x": pos[0], "y": pos[1], "z": pos[2], "vx": vel[0], "vy": vel[1], "vz": vel[2],
            "ax": 1e-6, "ay": -2e-6, "az": 1.5e-6, "tau": -2e-5 + 1e-6 * slot,
            "gamma": 1e-12, "dtau": 1e-9, "toe": toe, "toc": toe, "week": week, "tb": tb_tod,
            "slot": slot, "channel": k, "prn": k + 8, "system": "glonass", "health": 0,
            "en": 0, "ft": 2, "tgd": 0.0}


def example_for(prn: int, week: int, sow: float, slot: Optional[int] = None,
                leap_s: int = 18) -> dict:
    """Example ephemeris of channel id prn valid at GPS time (week, sow): tb is
    the nearest quarter hour of GLONASS time; slot defaults to the first slot
    of the channel."""
    if slot is None:
        slot = next(sl for sl, k in SLOT_CHANNEL.items() if k == glo.channel_of(prn))
    date, tod, _, _ = gps_to_glonass(week, sow, leap_s)
    tb = (round(tod / 900.0) * 900.0) % 86400.0
    if tb == 0.0 and tod > 43200:
        tb = 85500.0                                   # stay within the day
    wk, toe = glonass_to_gps(date, tb, leap_s)
    return example_ephemeris(slot, tb, wk, toe)


def example_almanac(slot: int, date: dt.date, leap_s: int = 18) -> dict:
    """Almanac of the example orbit of `slot` (see example_ephemeris) for the
    GLONASS day `date`: circular, first node passage of the day, node longitude
    at that instant. The example orbits have no J2 node drift, the almanac
    model has – they part by about 15 km a day, fine for the tests."""
    a = 25510e3
    n = math.sqrt(MU / a ** 3)
    plane = (slot - 1) // 8
    wk, sow = glonass_to_gps(date, 0.0, leap_s)
    t0 = wk * WEEK_S + sow                                   # 0 h GLONASS time, in GPS s
    u0 = math.radians(45.0 * ((slot - 1) % 8) + 15.0 * plane) + (n * t0) % (2 * math.pi)
    dt_node = ((-u0) % (2 * math.pi)) / n
    lam = math.radians(120.0 * plane) - OMEGA_E * (t0 + dt_node)
    lam = (lam + math.pi) % (2 * math.pi) - math.pi
    return {"system": "glonass", "slot": slot, "channel": SLOT_CHANNEL[slot], "lam": lam,
            "t_lam": dt_node, "di": math.radians(64.8 - 63.0),
            "dT": 2 * math.pi / n - T_MEAN, "dTdot": 0.0, "e": 0.0, "omega": 0.0,
            "tau": -2e-5 + 1e-6 * slot, "health": 0, "type": 1}


def almanac_words(a: dict) -> Dict[str, float]:
    k = a["channel"]
    return {"n_a": a["slot"], "lam": a["lam"] / math.pi, "di": a["di"] / math.pi,
            "ecc": a["e"], "tau_a": a["tau"], "cn_a": 1 - a["health"], "mn_a": a["type"],
            "h_a": k + 32 if k < 0 else k, "t_lam": a["t_lam"], "dT": a["dT"],
            "dTdot": a["dTdot"], "omega": a["omega"] / math.pi, "ln_a": 0}


def string_bits(m: int, values: Dict[str, float]) -> np.ndarray:
    """Bits (index = position 1…85) of string m with the Hamming check bits."""
    b = np.zeros(STRING_BITS + 1, dtype=np.int8)
    for w in words_of(m):
        write_word(b, values.get(w[0], 0.0) if w[0] != "m" else m, *w[2:])
    beta = hamming_bits(b)
    b[1:9] = beta[1:9]
    return b


def string_symbols(b: np.ndarray, d_prev: int = 0) -> np.ndarray:
    """200 symbols (±1, 10 ms) of a string: relative bi-binary data and time mark."""
    out = np.empty(STRING_SYMBOLS, dtype=np.float32)
    d = 0                                                   # bit 85: idle 0, relative start
    for t in range(STRING_BITS):
        p = STRING_BITS - t
        d = 0 if t == 0 else d ^ int(b[p])
        s = 1.0 - 2.0 * d
        out[2 * t], out[2 * t + 1] = s, -s                  # meander (first half +)
    out[DATA_SYMBOLS:] = 1.0 - 2.0 * glo.TIME_MARK
    return out


def encode_symbols(eph: dict, week: int, sow_start: float, n_symbols: int,
                   leap_s: int = 18) -> Tuple[np.ndarray, int]:
    """10-ms symbols from the string that contains GPS time sow_start.
    Returns (symbols, lead_ms) where lead_ms is how long that string had
    already been running at sow_start."""
    date, tod, n4, nt = gps_to_glonass(week, sow_start, leap_s)
    t0 = math.floor(tod / 2.0) * 2.0
    lead = int(round((tod - t0) * 1000))
    v = dict(eph, nt=nt, n4=n4, n=eph["slot"], bn=0, ln=0, ln5=0, tau_c=1e-9, tau_gps=9e-9,
             na=nt, p1=0, p2=0, p3=1, p4=0, en=eph.get("en", 0), ft=eph.get("ft", 2), mtype=1)
    alms = {s: example_almanac(s, date, leap_s) for s in SLOT_CHANNEL}
    out = []
    t = t0
    need = n_symbols + lead // 10 + STRING_SYMBOLS
    while sum(map(len, out)) < need:
        tday = t % 86400.0
        m = int(tday % 30.0 // 2) + 1
        tk = tday - tday % 30.0
        v.update(tk_h=int(tk // 3600), tk_m=int(tk % 3600 // 60), tk_s=int(tk % 60 // 30) * 30)
        w = v
        if m >= 6:                                  # almanac: frame f carries slots 5f−4 … 5f
            f = int(tday // 30) % 5 + 1
            slot = 5 * (f - 1) + (m - 6) // 2 + 1
            w = dict(v, **almanac_words(alms[slot])) if slot <= 24 else v
        out.append(string_symbols(string_bits(m, w)))
        t += 2.0
    return np.concatenate(out), lead
