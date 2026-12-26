"""Stages 10 and 15: GPS CNAV on L5 and L2C – messages, ephemeris, clock, encoder.

Source: IS-GPS-705J, section 20.3 (the same CNAV as on L2C).

Stream. 50 bit/s, rate-½ convolutional code (constraint length 7, G1 = 171,
G2 = 133 octal – the code of SBAS) encoded continuously across message
boundaries → 100 symbols/s. A message is 300 bits = 6 s:

    preamble 10001011 | PRN (6) | type (6) | TOW count (17) | alert (1) |
    … 238 bits of the type … | CRC-24Q (24)

The TOW count × 6 is the GPS time at the start of the *next* message; the
first symbol of a message starts at a 6-s epoch (3.3.3.1.1). The symbol
pairing (which of two symbols is G1) and the sign (Costas loop: 180°) are
unknown to a receiver that tracks I5 alone – both pairings are decoded, and
the preamble is searched in both polarities (with this code an inverted
symbol stream decodes to inverted bits). Only messages with a valid CRC
count.

Message types used here (figures 20-1 to 20-3, tables 20-I to 20-III):
10 (ephemeris 1, week, health), 11 (ephemeris 2) and 30 (clock, group
delays TGD/ISC, Klobuchar α/β). The clock part (bits 39–127) is the same in
all types 30–37. Orbit: table 20-II (semi-major axis A_REF + ΔA with its
rate, Δn₀ with its rate, Ω̇ relative to Ω̇_REF).

L5-I5 user (20.3.3.3.1.2.1): Δt_SV,L5I5 = Δt_SV − T_GD + ISC_L5I5.

L2C (IS-GPS-200, 30.3) carries the same messages at half the rate: 25 bit/s,
50 symbols/s, 12 s per message. The TOW count keeps its unit of 6 s and gives
the start of the next message; the first symbol starts at a 12-s epoch.
Clock: Δt_SV − T_GD + ISC_L2C; health: the L2 bit of type 10.
"""

from __future__ import annotations

import math
from dataclasses import dataclass, field
from types import SimpleNamespace
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np

from .inav import crc24q
from .sbas import conv_encode, viterbi_stream

PREAMBLE = (1, 0, 0, 0, 1, 0, 1, 1)
MSG_BITS = 300
MSG_S = 6.0                                # on L5
TOW_S = 6.0                                # unit of the TOW count, on L5 and L2C
MESSAGE_S = {"l5": 6.0, "l2c": 12.0}
SYMBOL_PERIODS = {"l5": 10, "l2c": 20}     # 1-ms code periods per symbol
WEEK_S = 604800.0

MU = 3.986005e14
OMEGA_E = 7.2921151467e-5
A_REF = 26559710.0
OMEGA_DOT_REF = -2.6e-9 * math.pi          # rad/s
F_REL = -4.442807633e-10
PI = math.pi

# (name, first bit (1-based), length, scale, signed, semicircles → radians)
_C = [("top", 39, 11, 300, False, False), ("ura_ned0", 50, 5, 1, True, False),
      ("ura_ned1", 55, 3, 1, False, False), ("ura_ned2", 58, 3, 1, False, False),
      ("toc", 61, 11, 300, False, False), ("af0", 72, 26, 2 ** -35, True, False),
      ("af1", 98, 20, 2 ** -48, True, False), ("af2", 118, 10, 2 ** -60, True, False)]
FIELDS = {
    10: [("week", 39, 13, 1, False, False), ("health_l1", 52, 1, 1, False, False),
         ("health_l2", 53, 1, 1, False, False), ("health_l5", 54, 1, 1, False, False),
         ("top", 55, 11, 300, False, False), ("ura_ed", 66, 5, 1, True, False),
         ("toe", 71, 11, 300, False, False), ("delta_a", 82, 26, 2 ** -9, True, False),
         ("a_dot", 108, 25, 2 ** -21, True, False), ("delta_n0", 133, 17, 2 ** -44, True, True),
         ("delta_n0_dot", 150, 23, 2 ** -57, True, True), ("m0", 173, 33, 2 ** -32, True, True),
         ("e", 206, 33, 2 ** -34, False, False), ("omega", 239, 33, 2 ** -32, True, True),
         ("isf", 272, 1, 1, False, False), ("l2c_phasing", 273, 1, 1, False, False)],
    11: [("toe", 39, 11, 300, False, False), ("omega0", 50, 33, 2 ** -32, True, True),
         ("i0", 83, 33, 2 ** -32, True, True), ("delta_omega_dot", 116, 17, 2 ** -44, True, True),
         ("idot", 133, 15, 2 ** -44, True, True), ("cis", 148, 16, 2 ** -30, True, False),
         ("cic", 164, 16, 2 ** -30, True, False), ("crs", 180, 24, 2 ** -8, True, False),
         ("crc", 204, 24, 2 ** -8, True, False), ("cus", 228, 21, 2 ** -30, True, False),
         ("cuc", 249, 21, 2 ** -30, True, False)],
    30: _C + [("tgd", 128, 13, 2 ** -35, True, False), ("isc_l1ca", 141, 13, 2 ** -35, True, False),
              ("isc_l2c", 154, 13, 2 ** -35, True, False),
              ("isc_l5i5", 167, 13, 2 ** -35, True, False),
              ("isc_l5q5", 180, 13, 2 ** -35, True, False),
              ("alpha0", 193, 8, 2 ** -30, True, False), ("alpha1", 201, 8, 2 ** -27, True, False),
              ("alpha2", 209, 8, 2 ** -24, True, False), ("alpha3", 217, 8, 2 ** -24, True, False),
              ("beta0", 225, 8, 2 ** 11, True, False), ("beta1", 233, 8, 2 ** 14, True, False),
              ("beta2", 241, 8, 2 ** 16, True, False), ("beta3", 249, 8, 2 ** 16, True, False),
              ("wn_op", 257, 8, 1, False, False)],
}
for _t in range(31, 38):
    FIELDS.setdefault(_t, list(_C))
NAMES = {0: "default", 10: "ephemeris 1", 11: "ephemeris 2", 30: "clock, iono, group delay",
         31: "clock, reduced almanac", 32: "clock, EOP", 33: "clock, UTC",
         34: "clock, differential corrections", 35: "clock, GGTO", 36: "clock, text",
         37: "clock, midi almanac", 12: "reduced almanac", 13: "clock differential corrections",
         14: "ephemeris differential corrections", 15: "text", 40: "integrity support"}


def _uint(bits: np.ndarray, first: int, n: int) -> int:
    v = 0
    for b in bits[first - 1:first - 1 + n]:
        v = (v << 1) | int(b)
    return v


def read_fields(bits: np.ndarray, mt: int) -> dict:
    out = {}
    for name, first, n, scale, signed, sc in FIELDS.get(mt, []):
        v = _uint(bits, first, n)
        if signed and v >> (n - 1):
            v -= 1 << n
        x = v * scale
        out[name] = x * PI if sc else (int(x) if scale == 1 or scale == 300 else x)
    return out


def write_fields(bits: np.ndarray, mt: int, values: dict) -> None:
    for name, first, n, scale, signed, sc in FIELDS.get(mt, []):
        x = values.get(name, 0)
        v = int(round((x / PI if sc else x) / scale))
        lo, hi = (-(1 << (n - 1)), (1 << (n - 1)) - 1) if signed else (0, (1 << n) - 1)
        if not lo <= v <= hi:
            raise ValueError(f"CNAV type {mt}: {name} = {x} outside {n} bits")
        v &= (1 << n) - 1
        for j in range(n):
            bits[first - 1 + j] = (v >> (n - 1 - j)) & 1


# ---------------------------------------------------------------------------
# messages from a track
# ---------------------------------------------------------------------------
@dataclass
class Message:
    symbol: int                     # index of its first symbol
    period: int                     # code period of its first symbol (track index + k0)
    sample: float
    bits: np.ndarray
    mt: int
    tow: int                        # TOW count (time of the next message / 6 s)
    duration: float = MSG_S
    invert_g2: bool = True          # variant of the convolutional code that gave it

    @property
    def t_start(self) -> float:
        """GPS second of week at the first symbol of the message."""
        return (self.tow * TOW_S - self.duration) % WEEK_S


@dataclass
class CnavChannel:
    prn: int
    symbols: int = 0
    messages: List[Message] = field(default_factory=list)
    ephemeris: Optional[dict] = None
    iono: Optional[dict] = None
    week: Optional[int] = None
    quality: float = 0.0
    note: str = ""
    system: str = "l5"

    @property
    def iono_utc(self) -> Optional[dict]:
        """Klobuchar α/β (type 30) in the form of the LNAV parameters."""
        return self.iono

    def counts(self) -> Dict[int, int]:
        out: Dict[int, int] = {}
        for m in self.messages:
            out[m.mt] = out.get(m.mt, 0) + 1
        return out

    def time_mark(self) -> Optional[dict]:
        """Code period ↔ transmit time (GPS second of week) at a message start."""
        if not self.messages:
            return None
        m = self.messages[0]
        return {"period": m.period, "tow_s": m.t_start, "sample": m.sample, "week": self.week}

    def as_dict(self) -> dict:
        return {"prn": self.prn, "system": self.system, "symbols": self.symbols,
                "messages": [{"period": m.period, "type": m.mt, "tow": m.tow}
                             for m in self.messages],
                "counts": self.counts(), "week": self.week, "time_mark": self.time_mark(),
                "ephemeris": self.ephemeris, "iono": self.iono, "quality": self.quality,
                "note": self.note}


def soft_symbols(track) -> Tuple[np.ndarray, np.ndarray]:
    """Soft symbols (L5: 10 ms, NH already wiped; L2C: 20 ms; sum of the prompt I)
    from the PLL part of a track, and the code period index of each."""
    from .tracking import MODE_PLL
    d = track.data
    ip = np.asarray(d["ip"], dtype=np.float64)
    mode = np.asarray(d["mode"])
    if track.bit_boundary is None:
        return np.zeros(0), np.zeros(0, dtype=np.int64)
    n = SYMBOL_PERIODS.get(track.system, 10)
    a = track.bit_boundary
    m = max(0, (len(ip) - a) // n)
    first = a + n * np.arange(m)
    sym = ip[a:a + m * n].reshape(m, n).sum(axis=1)
    good = (mode[a:a + m * n].reshape(m, n) == MODE_PLL).all(axis=1) & np.isfinite(sym)
    return sym[good], first[good]


def find_messages(bits: np.ndarray) -> List[Tuple[int, bool]]:
    """Message starts (bit index, inverted) with preamble and valid CRC."""
    pre = np.array(PREAMBLE, dtype=np.uint8)
    out = []
    for inv in (False, True):
        b = bits ^ np.uint8(inv)
        n = len(b) - MSG_BITS + 1
        if n < 1:
            break
        hits = (np.lib.stride_tricks.sliding_window_view(b[:n + 7], 8) == pre).all(axis=1)
        for i in np.flatnonzero(hits):
            if crc24q(b[i:i + 276]) == _uint(b, i + 277, 24):
                out.append((int(i), inv))
    return out


LEAD_SYMBOLS = 80        # before a message: the Viterbi decoder forgets its unknown start state
TAIL_SYMBOLS = 80        # after it: its last bits are certain


def _next_message(track, known: Dict[int, Message]) -> Optional[List[Message]]:
    """Live: the messages follow each other without a break, so the newest known one says where
    the next begins. Decodes that one alone. [] = nothing new yet; None = it is not there (weak
    signal, a gap): the caller searches the whole track."""
    n = SYMBOL_PERIODS[track.system]
    last, k0 = known[max(known)], getattr(track, "k0", 0)
    length = 2 * MSG_BITS * n
    end = len(track.data["ip"])
    count = (end + k0 - last.period) // length - 1          # complete ones after the known one
    if count < 1:
        return []
    begin = last.period + count * length - k0
    if track.bit_boundary is None or (begin - track.bit_boundary) % n:
        return None
    lead = min(LEAD_SYMBOLS, begin // n) // 2 * 2
    a = begin - lead * n
    part = SimpleNamespace(data={k: track.data[k][a:begin + length + TAIL_SYMBOLS * n]
                                 for k in ("ip", "mode")}, bit_boundary=0, system=track.system)
    soft, first = soft_symbols(part)
    if len(soft) >= lead + 2 * MSG_BITS and first[-1] == (len(soft) - 1) * n:
        bits, _ = viterbi_stream(soft, last.invert_g2)
        for i, inv in find_messages(bits):
            if i == lead // 2 and (m := _message(track, bits[i:i + MSG_BITS] ^ np.uint8(inv), begin,
                                                 (begin - track.bit_boundary) // n, last.invert_g2)):
                return [m]
    # its last bits may still be uncertain
    return None if end >= begin + length + TAIL_SYMBOLS * n else []


def _message(track, bits: np.ndarray, index: int, symbol: int, invert_g2: bool) -> Optional[Message]:
    """index: code period of its first symbol in the track"""
    if _uint(bits, 9, 6) != track.prn % 64:
        return None
    return Message(symbol=symbol, period=index + getattr(track, "k0", 0),
                   sample=float(track.data["sample"][index]), bits=bits,
                   mt=_uint(bits, 15, 6), tow=_uint(bits, 21, 17),
                   duration=MESSAGE_S["l2c" if track.system == "l2c" else "l5"],
                   invert_g2=invert_g2)


def decode_track(track, known: Optional[Dict[int, Message]] = None) -> CnavChannel:
    """known: messages decoded before, by code period (with k0). With them only new
    ones are looked for and returned."""
    system = "l2c" if track.system == "l2c" else "l5"
    if known:
        new = _next_message(track, known)
        if new is not None:
            return CnavChannel(prn=track.prn, messages=new, system=system)
    soft, first = soft_symbols(track)
    ch = CnavChannel(prn=track.prn, symbols=len(soft), system=system)
    if len(soft) < 2 * MSG_BITS + 20:
        ch.note = f"too few symbols (a message takes {MESSAGE_S[system]:.0f} s)"
        return ch
    # symbols must be continuous for the Viterbi decoder: use the longest run
    gaps = np.flatnonzero(np.diff(first) != SYMBOL_PERIODS[system])
    edges = [0] + list(gaps + 1) + [len(first)]
    a, b = max(zip(edges[:-1], edges[1:]), key=lambda r: r[1] - r[0])
    soft, first = soft[a:b], first[a:b]
    best = None
    for shift in (0, 1):
        for inv_g2 in (False, True):
            bits, q = viterbi_stream(soft[shift:], inv_g2)
            starts = find_messages(bits)
            if best is None or len(starts) > len(best[0]):
                best = (starts, bits, shift, q, inv_g2)
    starts, bits, shift, q, inv_g2 = best
    ch.quality = q
    for i, inv in starts:
        sym = shift + 2 * i
        m = _message(track, bits[i:i + MSG_BITS] ^ np.uint8(inv), int(first[sym]), sym, inv_g2)
        if m is not None:
            ch.messages.append(m)
    assemble(ch)
    if not ch.messages:
        ch.note = "no message with a valid CRC"
    return ch


def assemble(ch: CnavChannel) -> None:
    """Ephemeris from types 10 + 11 (same t_oe) and a clock message (30–37)."""
    e10 = e11 = clk = gd = None
    for m in ch.messages:
        f = read_fields(m.bits, m.mt)
        if m.mt == 10:
            e10 = f
            ch.week = f["week"]
        elif m.mt == 11:
            e11 = f
        elif 30 <= m.mt <= 37:
            clk = f
            if m.mt == 30:
                gd = f
                ch.iono = {k: f[k] for k in ("alpha0", "alpha1", "alpha2", "alpha3",
                                             "beta0", "beta1", "beta2", "beta3")}
    notes = []
    if e10 is None or e11 is None or clk is None:
        missing = [n for n, v in (("10", e10), ("11", e11), ("30–37", clk)) if v is None]
        notes.append("ephemeris incomplete (type " + ", ".join(missing) + " missing)")
    elif e10["toe"] != e11["toe"]:
        notes.append("types 10 and 11 of different t_oe")
    else:
        eph = dict(e10, **e11)
        eph.update({k: clk[k] for k in ("toc", "af0", "af1", "af2", "ura_ned0")})
        for k in ("tgd", "isc_l2c", "isc_l5i5", "isc_l5q5"):
            eph[k] = (gd or {}).get(k, 0.0)
        eph.update(system=ch.system, prn=ch.prn,
                   health=e10["health_l2" if ch.system == "l2c" else "health_l5"],
                   omega_dot=OMEGA_DOT_REF + e11["delta_omega_dot"])
        ch.ephemeris = eph
        if gd is None:
            notes.append("no type 30: T_GD and ISC set to 0")
    ch.note = "; ".join(notes)


def decode(tracks: Sequence) -> List[CnavChannel]:
    return [decode_track(tr) for tr in tracks]


# ---------------------------------------------------------------------------
# orbit and clock (table 20-II, 20.3.3.2.3)
# ---------------------------------------------------------------------------
def _tk(t: float, t_ref: float) -> float:
    d = t - t_ref
    if d > 302400.0:
        d -= WEEK_S
    elif d < -302400.0:
        d += WEEK_S
    return d


def _anomaly(eph: dict, t: float) -> Tuple[float, float]:
    tk = _tk(t, eph["toe"])
    a0 = A_REF + eph["delta_a"]
    n = math.sqrt(MU / a0 ** 3) + eph["delta_n0"] + 0.5 * eph["delta_n0_dot"] * tk
    m = eph["m0"] + n * tk
    e = eph["e"]
    ek = m
    for _ in range(30):
        d = (ek - e * math.sin(ek) - m) / (1 - e * math.cos(ek))
        ek -= d
        if abs(d) < 1e-14:
            break
    return ek, a0 + eph["a_dot"] * tk


def satellite_position(eph: dict, t: float) -> np.ndarray:
    """ECEF position [m] at GPS transmit time t (second of week)."""
    tk = _tk(t, eph["toe"])
    ek, ak = _anomaly(eph, t)
    e = eph["e"]
    v = math.atan2(math.sqrt(1 - e * e) * math.sin(ek), math.cos(ek) - e)
    phi = v + eph["omega"]
    s2, c2 = math.sin(2 * phi), math.cos(2 * phi)
    u = phi + eph["cus"] * s2 + eph["cuc"] * c2
    r = ak * (1 - e * math.cos(ek)) + eph["crs"] * s2 + eph["crc"] * c2
    i = eph["i0"] + eph["idot"] * tk + eph["cis"] * s2 + eph["cic"] * c2
    x, y = r * math.cos(u), r * math.sin(u)
    om = eph["omega0"] + (eph["omega_dot"] - OMEGA_E) * tk - OMEGA_E * eph["toe"]
    return np.array([x * math.cos(om) - y * math.cos(i) * math.sin(om),
                     x * math.sin(om) + y * math.cos(i) * math.cos(om),
                     y * math.sin(i)])


def clock_correction(eph: dict, t: float, with_tgd: bool = True) -> float:
    """Δt_SV [s] of the L5-I5 or L2C signal, incl. the relativistic term."""
    dt = _tk(t, eph["toc"])
    ek, ak = _anomaly(eph, t)
    d = eph["af0"] + eph["af1"] * dt + eph["af2"] * dt * dt \
        + F_REL * eph["e"] * math.sqrt(ak) * math.sin(ek)
    if with_tgd:
        d += -eph["tgd"] + eph["isc_l2c" if eph.get("system") == "l2c" else "isc_l5i5"]
    return d


def clock_drift(eph: dict) -> float:
    return eph["af1"]


# ---------------------------------------------------------------------------
# encoder for synthetic signals
# ---------------------------------------------------------------------------
SCHEDULE = (10, 11, 30)          # message types in turn (the real satellites vary)


def _raw_example(prn: int, toe: float, week: int) -> dict:
    """The orbit of navigation.example_ephemeris(prn) in CNAV form."""
    from .navigation import example_ephemeris
    e = example_ephemeris(prn, toe, week)
    return {"week": week, "health_l1": 0, "health_l2": 0, "health_l5": 0, "top": toe,
            "ura_ed": 0, "toe": toe, "delta_a": e["sqrt_a"] ** 2 - A_REF, "a_dot": 0.0,
            "delta_n0": e["delta_n"], "delta_n0_dot": 0.0, "m0": e["m0"], "e": e["e"],
            "omega": e["omega"], "isf": 0, "l2c_phasing": 0, "omega0": e["omega0"],
            "i0": e["i0"], "delta_omega_dot": e["omega_dot"] - OMEGA_DOT_REF,
            "idot": e["idot"], "cis": e["cis"], "cic": e["cic"], "crs": e["crs"],
            "crc": e["crc"], "cus": e["cus"], "cuc": e["cuc"], "toc": toe, "ura_ned0": 0,
            "ura_ned1": 0, "ura_ned2": 0, "af0": e["af0"], "af1": e["af1"], "af2": 0.0,
            "tgd": e["tgd"], "isc_l1ca": 0.0, "isc_l2c": 1.5e-9, "isc_l5i5": 2e-9,
            "isc_l5q5": 2.5e-9, "wn_op": week % 256, **_iono_example()}


def _iono_example() -> dict:
    from .navigation import EXAMPLE_IONO_UTC as io
    return {k: io[k] for k in ("alpha0", "alpha1", "alpha2", "alpha3",
                               "beta0", "beta1", "beta2", "beta3")}


def message_bits(mt: int, prn: int, tow_count: int, values: dict) -> np.ndarray:
    b = np.zeros(MSG_BITS, dtype=np.uint8)
    b[:8] = PREAMBLE
    for first, n, v in ((9, 6, prn), (15, 6, mt), (21, 17, tow_count)):
        for j in range(n):
            b[first - 1 + j] = (v >> (n - 1 - j)) & 1
    write_fields(b, mt, values)
    c = crc24q(b[:276])
    for j in range(24):
        b[276 + j] = (c >> (23 - j)) & 1
    return b


def example_ephemeris(prn: int, toe: float, week: int, system: str = "l5") -> dict:
    """The example orbit as a receiver decodes it (quantised by the fields)."""
    v = _raw_example(prn, toe, week)
    e10 = read_fields(message_bits(10, prn, 1, v), 10)
    e11 = read_fields(message_bits(11, prn, 1, v), 11)
    c = read_fields(message_bits(30, prn, 1, v), 30)
    eph = dict(e10, **e11)
    eph.update({k: c[k] for k in ("toc", "af0", "af1", "af2", "ura_ned0", "tgd",
                                  "isc_l2c", "isc_l5i5", "isc_l5q5")})
    eph.update(system=system, prn=prn, health=0, omega_dot=OMEGA_DOT_REF + e11["delta_omega_dot"])
    return eph


def encode_symbols(prn: int, week: int, sow_start: float, n_symbols: int,
                   system: str = "l5") -> Tuple[np.ndarray, int]:
    """±1 symbols (L5: 100/s, L2C: 50/s; logic 0 → +1) from the message that contains GPS time
    sow_start. Returns (symbols, lead_ms): how long that message had already
    been running at sow_start. The encoder runs one message ahead, so that
    its registers hold the end of the previous message (continuous FEC)."""
    from .navigation import toe_for
    dur = MESSAGE_S[system]
    t0 = math.floor(sow_start / dur) * dur
    lead = int(round((sow_start - t0) * 1000))
    v = _raw_example(prn, toe_for(t0), week)
    bits = []
    t = t0 - dur
    need = (n_symbols + lead // SYMBOL_PERIODS[system]) // 2 + MSG_BITS + 10
    while len(bits) < need + MSG_BITS:
        idx = int(round(t / dur))
        mt = SCHEDULE[idx % len(SCHEDULE)]
        bits.extend(message_bits(mt, prn, int(((t + dur) % WEEK_S) // TOW_S), v))
        t += dur
    sym = conv_encode(np.array(bits, dtype=np.uint8))[2 * MSG_BITS:]   # drop the lead-in
    return (1.0 - 2.0 * sym).astype(np.float32), lead
