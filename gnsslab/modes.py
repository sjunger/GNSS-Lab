"""Stage 20: own reception of aircraft (ADS-B, Mode S on 1090 MHz) – receive only.

Every airliner sends its position about twice a second, unencrypted: "extended
squitter", Mode S downlink format 17 (ICAO Annex 10 Volume IV, RTCA DO-260B).

Signal: pulses at 1090 MHz, 1 Mbit/s. A preamble of four pulses of 0.5 µs at 0, 1.0,
3.5 and 4.5 µs, from 8 µs on the data: a bit of 1 µs is a pulse in its first half (1)
or in its second (0). Only the power counts, not the phase. Messages have 56 or 112
bits, the last 24 are the CRC (generator 0x1FFF409).

  DF 17, 18   ADS-B: position, velocity, call sign, quality of the GNSS position
  DF 11       address of the aircraft (all-call reply)
  DF 4, 20    altitude, DF 5, 21 squawk: replies to a radar. Their CRC is XORed with the
              address, so they are taken only from aircraft already known.

Positions are sent in the Compact Position Reporting format (CPR): 17 bits each for
latitude and longitude within a zone, in two variants (even, odd). An even and an
odd message together give the position on the globe; after that one is enough.

`Aircraft` keeps what is known of each aircraft; `readsb()` returns it in the format of
the online networks, so that adsb.Watch (stage 11) can assess it as well.

Synthetic signals (`synth`) are written to files only and never transmitted.
"""

from __future__ import annotations

import math
import time
from collections import deque
from dataclasses import dataclass, field
from typing import Dict, Iterable, List, Optional, Sequence, Tuple

import numpy as np

F_MODES = 1090e6                 # Hz
FS = 4e6                         # sample rate: two samples per pulse
LONG, SHORT = 112, 56            # bits
CRC_POLY = 0xFFF409              # 24 bits, without the leading one
PULSES = (0.0, 1.0, 3.5, 4.5)    # µs, preamble
QUIET = (0.5, 1.5, 2.0, 2.5, 3.0, 4.0, 5.0, 5.5, 6.0, 6.5, 7.0, 7.5)
DATA_US = 8.0
CLEAR_RATIO = 10.0               # a preamble this clear should give a message
MIN_RATIO = 2.0                  # weakest preamble pulse over the mean of the quiet places
PAIR_S = 10.0                    # even and odd position at most this far apart
FORGET_S = 60.0                  # aircraft not heard for this long are dropped from the list
MAX_RANGE_KM = 600.0             # beyond the radio horizon of any aircraft
KT, FT = 1852.0 / 3600.0, 0.3048


# ---------------------------------------------------------------------------
# CRC
# ---------------------------------------------------------------------------
def _syndromes() -> np.ndarray:
    """Remainder that each single bit leaves, for a 112-bit message (a 56-bit one: the last 56)."""
    out = np.empty(LONG, dtype=np.uint32)
    r = 1
    for i in range(LONG - 1, -1, -1):
        out[i] = r
        r <<= 1
        if r & 0x1000000:
            r ^= 0x1000000 | CRC_POLY
    return out


SYNDROMES = _syndromes()


def crc(bits: np.ndarray) -> np.ndarray:
    """Remainder of messages [..., 56 or 112]; 0 = valid."""
    bits = np.asarray(bits)
    s = SYNDROMES[LONG - bits.shape[-1]:]
    return np.bitwise_xor.reduce(np.where(bits != 0, s, np.uint32(0)), axis=-1)


def to_bits(hexa: str) -> np.ndarray:
    return np.unpackbits(np.frombuffer(bytes.fromhex(hexa), dtype=np.uint8))


def to_hex(bits: np.ndarray) -> str:
    return np.packbits(bits).tobytes().hex().upper()


def _u(bits: np.ndarray, first: int, n: int) -> int:
    """Unsigned number of n bits, the first one counted from 1."""
    v = 0
    for b in bits[first - 1:first - 1 + n]:
        v = v << 1 | int(b)
    return v


# ---------------------------------------------------------------------------
# From the samples to messages
# ---------------------------------------------------------------------------
@dataclass
class Message:
    t: float                      # time of the preamble [s of the stream]
    bits: np.ndarray
    df: int
    icao: int
    level: float = 0.0            # power of the pulses [dB relative to full scale]
    repaired: bool = False

    @property
    def hex(self) -> str:
        return to_hex(self.bits)


class Demodulator:
    """Finds messages in a continuous stream of blocks."""

    def __init__(self, fs: float = FS, repair: bool = True):
        self.half = int(round(fs * 0.5e-6))              # samples per half bit
        if self.half < 1 or abs(self.half - fs * 0.5e-6) > 1e-6:
            raise ValueError("the sample rate must be a multiple of 2 MS/s")
        self.fs, self.repair = fs, repair
        self.length = int(DATA_US + LONG) * 2 * self.half
        self.rest = np.zeros(0, dtype=np.float32)
        self.pos = 0                                     # absolute index of rest[0]
        self.known: Dict[int, float] = {}                # address → time last confirmed by a CRC
        self.preambles = 0
        self.good = self.unreadable = 0                  # clear DF 17 messages: read, not readable
        self._free = 0                                   # end of the last message
        self._read_until = 0                             # the same for the count of unreadable ones

    def feed(self, iq: np.ndarray, start: Optional[int] = None) -> List[Message]:
        """iq: next samples (full scale 1). start: their absolute index; samples missing in
        between end the message in progress."""
        x = (iq.real * iq.real + iq.imag * iq.imag).astype(np.float32)
        if start is not None and start != self.pos + self.rest.size:
            self.rest, self.pos = np.zeros(0, dtype=np.float32), start
        x = np.concatenate([self.rest, x])
        h, n = self.half, x.size - self.length
        if n <= 0:
            self.rest = x
            return []
        out = self._search(x, n, h)
        self.rest, self.pos = x[n:], self.pos + n
        return out

    def _search(self, x: np.ndarray, n: int, h: int) -> List[Message]:
        # power of half a bit that begins at every sample
        c = np.concatenate([[0.0], np.cumsum(x, dtype=np.float64)])
        p = (c[h:] - c[:-h]) / h
        at = lambda us: p[int(us * 2) * h:][:n]          # noqa: E731
        low = np.minimum(np.minimum(at(0.0), at(1.0)), np.minimum(at(3.5), at(4.5)))
        quiet = sum(at(q) for q in QUIET) / len(QUIET)
        cand = np.flatnonzero(low > MIN_RATIO * quiet)
        self.preambles += cand.size
        if not cand.size:
            return []
        first = cand[:, None] + (int(DATA_US) + np.arange(LONG)) * 2 * h
        a, b = p[first], p[first + h]
        bits = (a > b).astype(np.uint8)
        diff = np.abs(a - b)
        level = sum(p[cand + int(q * 2) * h] for q in PULSES) / 4
        df = bits[:, :5] @ np.array([16, 8, 4, 2, 1])
        long_crc, short_crc = crc(bits), crc(bits[:, :SHORT])
        # The same message shows up at neighbouring samples: take the clearest.
        clear = diff.sum(axis=1)
        found = []
        for j in range(cand.size):
            t = (self.pos + int(cand[j])) / self.fs
            m = self._check(bits[j], int(df[j]), int(long_crc[j]), int(short_crc[j]), diff[j], t)
            if m is not None:
                m.level = 10 * math.log10(max(float(level[j]), 1e-12))
                found.append((self.pos + int(cand[j]), float(clear[j]), m))
        out = []
        for k, q, m in found:
            if out and k < out[-1][0] + 2 * h and m.repaired <= out[-1][2].repaired and \
                    (q > out[-1][1] or m.repaired < out[-1][2].repaired):
                out[-1] = (k, q, m)
            elif k >= self._free:
                out.append((k, q, m))
            else:
                continue
            self._free = k + int(DATA_US + m.bits.size) * 2 * h
        self._count_clear(cand, df, low[cand] > CLEAR_RATIO * quiet[cand], out, h)
        for _, _, m in out:
            if m.df in (11, 17, 18) and not m.repaired:
                self.known[m.icao] = m.t
        return [m for _, _, m in out]

    def _count_clear(self, cand, df, clear, out, h: int) -> None:
        """How many clear ADS-B messages could not be read (mostly two at the same time)."""
        begin = np.array([k for k, _, _ in out], dtype=np.int64)
        self.good += sum(m.df == 17 for _, _, m in out)
        busy = -1
        for k in cand[clear & (df == 17)] + self.pos:
            i = np.searchsorted(begin, k + 2 * h) - 1        # within or at a message that was read?
            if k < busy or (i >= 0 and k < begin[i] + self.length) or k < self._read_until:
                continue
            self.unreadable += 1
            busy = k + self.length
        if out:
            self._read_until = max(k + int(DATA_US + m.bits.size) * 2 * h for k, _, m in out)
        self._read_until = max(self._read_until, busy)

    def _check(self, bits: np.ndarray, df: int, long_crc: int, short_crc: int,
               diff: np.ndarray, t: float) -> Optional[Message]:
        if df in (17, 18):
            fixed = False
            if long_crc:
                # one wrong bit, only if it is one of the six least certain, not in the format
                if not self.repair:
                    return None
                hit = np.flatnonzero(SYNDROMES == long_crc)
                if not hit.size or hit[0] < 5 or hit[0] not in np.argsort(diff)[:6]:
                    return None
                bits, fixed = bits.copy(), True
                bits[hit[0]] ^= 1
            icao = _u(bits, 9, 24)
            if fixed and not self._recent(icao, t):
                return None
            return Message(t, bits.copy(), df, icao, repaired=fixed) if icao else None
        if df == 11 and short_crc == 0:
            icao = _u(bits, 9, 24)
            return Message(t, bits[:SHORT].copy(), df, icao) if icao else None
        if df in (4, 5) and self._recent(short_crc, t):
            return Message(t, bits[:SHORT].copy(), df, short_crc)
        if df in (20, 21) and self._recent(long_crc, t):
            return Message(t, bits.copy(), df, long_crc)
        return None

    def _recent(self, icao: int, t: float) -> bool:
        return t - self.known.get(icao, -1e9) < FORGET_S


# ---------------------------------------------------------------------------
# Compact Position Reporting
# ---------------------------------------------------------------------------
def cpr_nl(lat: float) -> int:
    """Number of longitude zones at a latitude (59 at the equator, 1 at the poles)."""
    lat = abs(lat)
    if lat < 1e-9:
        return 59
    if lat >= 87.0:
        return 2 if lat == 87.0 else 1
    a = 1 - math.cos(math.pi / 30)
    return int(2 * math.pi / math.acos(1 - a / math.cos(math.radians(lat)) ** 2))


def cpr_encode(lat: float, lon: float, odd: int, surface: bool = False) -> Tuple[int, int]:
    span = 90.0 if surface else 360.0
    d_lat = span / (60 - odd)
    yz = math.floor(2 ** 17 * (lat % d_lat) / d_lat + 0.5)
    r_lat = d_lat * (yz / 2 ** 17 + math.floor(lat / d_lat))
    d_lon = span / max(cpr_nl(r_lat) - odd, 1)
    xz = math.floor(2 ** 17 * (lon % d_lon) / d_lon + 0.5)
    return yz % 2 ** 17, xz % 2 ** 17


def cpr_global(even: Tuple[int, int], odd: Tuple[int, int], last_odd: bool
               ) -> Optional[Tuple[float, float]]:
    """Position in the air from an even and an odd message; None if they do not belong together."""
    y0, x0, y1, x1 = (v / 2 ** 17 for v in (*even, *odd))
    j = math.floor(59 * y0 - 60 * y1 + 0.5)
    lat0, lat1 = 6.0 * (j % 60 + y0), 360.0 / 59 * (j % 59 + y1)
    lat0, lat1 = (v - 360 if v >= 270 else v for v in (lat0, lat1))
    if abs(lat0) > 90 or abs(lat1) > 90 or cpr_nl(lat0) != cpr_nl(lat1):
        return None
    lat = lat1 if last_odd else lat0
    nl = cpr_nl(lat)
    n = max(nl - int(last_odd), 1)
    m = math.floor(x0 * (nl - 1) - x1 * nl + 0.5)
    lon = 360.0 / n * (m % n + (x1 if last_odd else x0))
    return lat, (lon + 180.0) % 360.0 - 180.0


def cpr_local(y: int, x: int, odd: int, ref: Tuple[float, float], surface: bool = False
              ) -> Tuple[float, float]:
    """Position from one message, the one nearest to ref (known to half a zone: 180 NM in the
    air, 45 NM on the ground)."""
    span = 90.0 if surface else 360.0
    d_lat = span / (60 - odd)
    y, x = y / 2 ** 17, x / 2 ** 17
    lat = d_lat * (math.floor(0.5 + ref[0] / d_lat - y) + y)
    d_lon = span / max(cpr_nl(lat) - odd, 1)
    lon = d_lon * (math.floor(0.5 + ref[1] / d_lon - x) + x)
    return lat, (lon + 180.0) % 360.0 - 180.0


# ---------------------------------------------------------------------------
# Contents
# ---------------------------------------------------------------------------
CHARSET = "#ABCDEFGHIJKLMNOPQRSTUVWXYZ##### ###############0123456789######"
EMERGENCY = ("", "general emergency", "medical", "minimum fuel", "no radio", "unlawful interference",
             "downed aircraft", "")


def squawk(b: np.ndarray) -> str:
    """Mode A code from its 13 bits C1 A1 C2 A2 C4 A4 X B1 D1 B2 D2 B4 D4."""
    c1, a1, c2, a2, c4, a4, _, b1, d1, b2, d2, b4, d4 = (int(v) for v in b)
    return f"{a4 * 4 + a2 * 2 + a1}{b4 * 4 + b2 * 2 + b1}{c4 * 4 + c2 * 2 + c1}{d4 * 4 + d2 * 2 + d1}"


def _gillham(b: np.ndarray) -> Optional[int]:
    """Altitude in steps of 100 ft from the Gray code of old altimeters (13 bits as in squawk)."""
    c1, a1, c2, a2, c4, a4, _, b1, d1, b2, d2, b4, d4 = (int(v) for v in b)

    def gray(bits):
        v = last = 0
        for x in bits:
            last ^= x
            v = v << 1 | last
        return v
    n500, n100 = gray((d2, d4, a1, a2, a4, b1, b2, b4)), gray((c1, c2, c4))
    if d1 or n100 in (0, 5, 6):
        return None
    n100 = 5 if n100 == 7 else n100
    if n500 % 2:
        n100 = 6 - n100
    return n500 * 500 + n100 * 100 - 1300


def altitude(b: np.ndarray) -> Optional[int]:
    """Barometric altitude [ft] from 13 bits (DF 4, 20) or 12 (position message, no M bit)."""
    b = np.asarray(b)
    if b.size == 12:
        b = np.concatenate([b[:6], [0], b[6:]])
    if not b.any() or b[6]:                              # nothing, or metric (not in use)
        return None
    if b[8]:                                             # Q bit: steps of 25 ft
        return 25 * _u(np.delete(b, [6, 8]), 1, 11) - 1000
    return _gillham(b)


def decode_me(me: np.ndarray) -> dict:
    """Contents of the 56 bits of an extended squitter."""
    tc, z = _u(me, 1, 5), {}
    z["tc"] = tc
    if 1 <= tc <= 4:
        z["flight"] = "".join(CHARSET[_u(me, 9 + 6 * i, 6)] for i in range(8)).replace("#", "").strip()
        z["category"] = f"{'DCBA'[tc - 1]}{_u(me, 6, 3)}"
    elif 5 <= tc <= 8 or 9 <= tc <= 18 or 20 <= tc <= 22:
        z.update(odd=int(me[21]), cpr=(_u(me, 23, 17), _u(me, 40, 17)), surface=tc <= 8)
        if tc <= 8:
            z["ground"] = True
            v = _u(me, 6, 7)
            z["gs"] = _surface_speed(v)
            if me[12]:
                z["track"] = _u(me, 14, 7) * 360.0 / 128
        else:
            z["ground"] = False
            alt = me[8:20]
            if tc >= 20:
                z["alt_geom"] = round(_u(alt, 1, 12) / FT) if alt.any() else None
            else:
                z["alt_baro"] = altitude(alt)
                z["nic_b"] = int(me[7])
    elif tc == 19:
        z.update(_velocity(me))
    elif tc == 28 and _u(me, 6, 3) == 1:
        z["emergency"] = EMERGENCY[_u(me, 9, 3)]
        z["squawk"] = squawk(me[11:24])
    elif tc == 29 and _u(me, 6, 2) == 1:
        z.update(nac_p=_u(me, 40, 4), sil=_u(me, 45, 2))
    elif tc == 31 and _u(me, 6, 3) in (0, 1):
        z["version"] = _u(me, 41, 3)
        if z["version"]:
            z.update(nic_a=int(me[43]), nac_p=_u(me, 45, 4), sil=_u(me, 51, 2))
    return z


def _surface_speed(v: int) -> Optional[float]:
    if v == 0 or v > 124:
        return None
    if v == 1:
        return 0.0
    for first, start, step in ((124, 175, 0), (109, 100, 5), (94, 70, 2), (39, 15, 1), (13, 2, 0.5),
                               (9, 1, 0.25), (2, 0.125, 0.125)):
        if v >= first:
            return start + (v - first) * step
    return None


def _velocity(me: np.ndarray) -> dict:
    st, z = _u(me, 6, 3), {}
    if st in (1, 2):                                     # over ground, from GNSS
        k = 4 if st == 2 else 1
        ew, ns = _u(me, 15, 10), _u(me, 26, 10)
        if ew and ns:
            e = (ew - 1) * k * (-1 if me[13] else 1)
            n = (ns - 1) * k * (-1 if me[24] else 1)
            z.update(gs=math.hypot(e, n), track=math.degrees(math.atan2(e, n)) % 360.0)
    elif st in (3, 4):                                   # through the air (no GNSS velocity)
        v = _u(me, 26, 10)
        if v:
            z["tas" if me[24] else "ias"] = (v - 1) * (4 if st == 4 else 1)
        if me[13]:
            z["heading"] = _u(me, 15, 10) * 360.0 / 1024
    else:
        return z
    vr = _u(me, 38, 9)
    if vr:
        z["vert_rate"] = (vr - 1) * 64 * (-1 if me[36] else 1)
    return z


def nic(tc: int, a: int = 0, b: int = 0) -> Optional[int]:
    """Navigation Integrity Category from the type code of a position and the supplements."""
    table = {5: 11, 6: 10, 7: 9 if a else 8, 8: 6 if a else 0, 9: 11, 10: 10, 11: 9 if a and b else 8,
             12: 7, 13: 6, 14: 5, 15: 4, 16: 3 if a and b else 2, 17: 1, 18: 0,
             20: 11, 21: 10, 22: 0}
    return table.get(tc)


# ---------------------------------------------------------------------------
# Aircraft
# ---------------------------------------------------------------------------
@dataclass
class Aircraft:
    icao: int
    flight: str = ""
    category: str = ""
    lat: Optional[float] = None
    lon: Optional[float] = None
    alt_baro: Optional[int] = None       # ft
    alt_geom: Optional[int] = None       # ft
    ground: bool = False
    gs: Optional[float] = None           # kt
    track: Optional[float] = None        # °
    vert_rate: Optional[int] = None      # ft/min
    squawk: str = ""
    emergency: str = ""
    nic: Optional[int] = None
    nac_p: Optional[int] = None
    sil: Optional[int] = None
    version: Optional[int] = None
    level: float = -99.0                 # dBFS, smoothed
    messages: int = 0
    first: float = 0.0
    seen: float = 0.0                    # time of the last message
    seen_pos: Optional[float] = None
    adsb: bool = False
    no_pos: Optional[float] = None       # since when it says that it has no position
    trail: deque = field(default_factory=lambda: deque(maxlen=600))   # (t, lat, lon)
    _cpr: Dict[int, tuple] = field(default_factory=dict)
    _nic_a: int = 0
    _bad: int = 0                        # positions in a row that did not fit

    @property
    def hex(self) -> str:
        return f"{self.icao:06x}"


def distance_km(lat1: float, lon1: float, lat2: float, lon2: float) -> float:
    from .adsb import distance_m
    return distance_m(lat1, lon1, lat2, lon2) / 1000.0


class Aircrafts:
    """All aircraft heard. ref: (lat, lon) of the receiver, if known: for distances, positions on
    the ground and to recognise impossible positions. It stays in the computer."""

    def __init__(self, ref: Optional[Tuple[float, float]] = None):
        self.ref = ref
        self.all: Dict[int, Aircraft] = {}
        self.messages = 0
        self.range_km = 0.0
        self.reach = np.zeros(36)                        # farthest position per 10° of direction [km]

    def add(self, m: Message) -> Aircraft:
        a = self.all.get(m.icao)
        if a is None:
            a = self.all[m.icao] = Aircraft(m.icao, first=m.t, level=m.level)
        self.messages += 1
        a.messages += 1
        a.seen = m.t
        a.level += 0.2 * (m.level - a.level)
        if m.df in (17, 18):
            # DF 18: only CF 0 and 1 are the aircraft's own data
            if m.df == 17 or _u(m.bits, 6, 3) <= 1:
                a.adsb = True
                self._squitter(a, m, decode_me(m.bits[32:88]))
        elif m.df in (4, 20):
            alt = altitude(m.bits[19:32])
            if alt is not None:
                a.alt_baro = alt
        elif m.df in (5, 21):
            a.squawk = squawk(m.bits[19:32])
        return a

    def _squitter(self, a: Aircraft, m: Message, z: dict) -> None:
        for k in ("flight", "category", "alt_baro", "alt_geom", "ground", "gs", "track", "vert_rate",
                  "squawk", "emergency", "nac_p", "sil", "version"):
            if z.get(k) is not None:
                setattr(a, k, z[k])
        if "nic_a" in z:
            a._nic_a = z["nic_a"]
        if z["tc"] == 0 and a.no_pos is None:            # "no position": its GNSS is lost
            a.no_pos = m.t
        if "cpr" in z:
            a.no_pos = None
            a.nic = nic(z["tc"], a._nic_a, z.get("nic_b", 0))
            self._position(a, m.t, z)

    def _position(self, a: Aircraft, t: float, z: dict) -> None:
        y, x = z["cpr"]
        odd, surface = z["odd"], z["surface"]
        a._cpr[odd] = (t, y, x, surface)
        near = (a.lat, a.lon) if a.lat is not None and t - a.seen_pos < FORGET_S else None
        pos = None
        if near is not None:
            pos = cpr_local(y, x, odd, near, surface)
        elif surface:
            pos = cpr_local(y, x, odd, self.ref, True) if self.ref else None
        else:
            other = a._cpr.get(1 - odd)
            if other and t - other[0] <= PAIR_S and not other[3]:
                pair = ((other[1], other[2]), (y, x))
                pos = cpr_global(*(pair if odd else pair[::-1]), bool(odd))
        if pos is None:
            return
        if self.ref and distance_km(*pos, *self.ref) > MAX_RANGE_KM:
            return
        if near is not None:
            # faster than any aircraft: wrong, or the old position was
            if distance_km(*pos, *near) > 0.5 + 0.7 * (t - a.seen_pos):
                a._bad += 1
                if a._bad >= 3:
                    a.lat = a.lon = a.seen_pos = None
                    a._cpr.clear()
                    a.trail.clear()
                    a._bad = 0
                return
        a._bad = 0
        a.lat, a.lon, a.seen_pos = pos[0], pos[1], t
        if not a.trail or t - a.trail[-1][0] >= 4.0:
            a.trail.append((t, *pos))
        if self.ref:
            d, az = self.distance_bearing(a)
            self.range_km = max(self.range_km, d)
            self.reach[int(az // 10) % 36] = max(self.reach[int(az // 10) % 36], d)

    LOST_S, LOST_MAX_S = 5.0, 600.0

    def lost(self, a: Aircraft, now: float) -> bool:
        """It had a position and has reported for LOST_S that it has none any more."""
        return a.no_pos is not None and a.seen_pos is not None and not a.ground and \
            a.seen - a.no_pos >= self.LOST_S and now - a.seen_pos < self.LOST_MAX_S

    def current(self, now: float) -> List[Aircraft]:
        """Aircraft heard within FORGET_S, older ones are forgotten."""
        self.all = {k: a for k, a in self.all.items() if now - a.seen < FORGET_S}
        return sorted(self.all.values(), key=lambda a: a.icao)

    def distance_bearing(self, a: Aircraft) -> Optional[Tuple[float, float]]:
        """km and ° from the receiver"""
        if self.ref is None or a.lat is None:
            return None
        p1, p2, dl = math.radians(self.ref[0]), math.radians(a.lat), math.radians(a.lon - self.ref[1])
        az = math.atan2(math.sin(dl) * math.cos(p2),
                        math.cos(p1) * math.sin(p2) - math.sin(p1) * math.cos(p2) * math.cos(dl))
        return distance_km(a.lat, a.lon, *self.ref), math.degrees(az) % 360.0

    def readsb(self, now: float, clock: Optional[float] = None) -> dict:
        """In the format of the online networks (adsb.parse, adsb.Watch).
        clock: computer time [s since 1970] of `now`."""
        out = []
        for a in self.current(now):
            d = {"hex": a.hex, "type": "adsb_icao" if a.adsb else "mode_s", "flight": a.flight,
                 "category": a.category, "alt_baro": "ground" if a.ground else a.alt_baro,
                 "alt_geom": a.alt_geom, "gs": a.gs, "track": a.track, "baro_rate": a.vert_rate,
                 "squawk": a.squawk, "emergency": a.emergency, "nic": a.nic, "nac_p": a.nac_p,
                 "sil": a.sil, "version": a.version, "messages": a.messages,
                 "seen": round(now - a.seen, 1), "rssi": round(a.level, 1)}
            if a.lat is not None:
                d.update(lat=a.lat, lon=a.lon, seen_pos=round(now - a.seen_pos, 1))
                if self.lost(a, now):            # as readsb: the last good position and its time
                    good = (time.time() if clock is None else clock) - (now - a.seen_pos)
                    d.update(gpsOkBefore=round(good, 1), gpsOkLat=a.lat, gpsOkLon=a.lon,
                             seen_pos=d["seen"])
            out.append({k: v for k, v in d.items() if v is not None and v != ""})
        return {"now": time.time() if clock is None else clock, "messages": self.messages,
                "aircraft": out}


def record_params(lna: int = 24, vga: int = 30, serial: Optional[str] = None,
                  antenna_power: bool = False):
    """Settings of the HackRF. The supply through the antenna cable is off unless asked for: the
    HackRF gives 50 mA at most, a preamplifier with its own supply needs none."""
    from .hackrf import RecordParams
    return RecordParams(duration=None, fs=FS, fc=F_MODES, lna=lna, vga=vga, bandwidth=3.5e6,
                        antenna_power=antenna_power, serial=serial)


class Receiver:
    """Demodulator and aircraft list for a source of samples (live.FileSource, live.HackRFSource)."""
    ASSESS_S = 10.0

    def __init__(self, source, ref: Optional[Tuple[float, float]] = None):
        from .adsb import Watch
        self.source, self.fs = source, source.fs
        self.demod, self.aircraft = Demodulator(source.fs), Aircrafts(ref)
        self.tracks, self._track_due = Tracks(), 0.0
        self.end = 0
        self.busy = 0.0                                  # computing time [s]
        self.log: deque = deque(maxlen=500)              # the last messages
        self.clipped = 0.0                               # share of samples at full scale
        self.noise = -99.0                               # mean power [dBFS]
        self.watch, self.assessment = Watch(source="own reception", radius_nm=250), None
        self._assessed = 0.0
        self._scale = 1.0 / {"int8": 128, "uint8": 128, "int16": 32768}.get(source.fmt.name, 1)
        self._dc: Optional[complex] = None
        self._count = (0.0, 0)
        self.rate = 0.0                                  # messages per second
        self._centre = ref

    @property
    def now(self) -> float:
        return self.end / self.fs

    def step(self, max_blocks: int = 20) -> int:
        blocks = self.source.fetch(max_blocks)
        t = time.thread_time()
        for start, iq in blocks:
            iq = iq * np.float32(self._scale)
            v = np.abs(iq.view(np.float32))
            self.clipped += 0.1 * (float(np.mean(v > 0.985)) - self.clipped)
            m = complex(iq.mean())                       # the HackRF adds a constant
            self._dc = m if self._dc is None else self._dc + 0.2 * (m - self._dc)
            iq = iq - np.complex64(self._dc)
            self.noise = 10 * math.log10(max(float(np.vdot(iq, iq).real) / iq.size, 1e-12))
            for msg in self.demod.feed(iq, start):
                self.aircraft.add(msg)
                self.log.append(msg)
            self.end = start + iq.size
            if self.now >= self._track_due:
                self._track_due = self.now + 1.0
                self.tracks.add(self.aircraft.readsb(self.now, self.clock))
        self.busy += time.thread_time() - t
        t0, n0 = self._count
        if self.now - t0 >= 5.0:
            self.rate = (self.aircraft.messages - n0) / (self.now - t0)
            self._count = (self.now, self.aircraft.messages)
        if self.now - self._assessed >= self.ASSESS_S:
            self._assessed = self.now
            self.assessment = self.watch.assess(self.aircraft.readsb(self.now, self.clock))
        return len(blocks)

    @property
    def clock(self) -> float:
        """Computer time that belongs to `now`."""
        return self.source.reference_time + self.now

    def run(self, stop, callback=None, interval: float = 1.0, duration: Optional[float] = None) -> None:
        """Until stopped, the source ends or `duration` seconds of signal are through."""
        self.source.start()
        due = time.time() + interval
        try:
            while not stop.is_set():
                n = self.step()
                if duration is not None and self.now >= duration:
                    break
                if callback and time.time() >= due:
                    callback(self.snapshot())
                    due = time.time() + interval
                if not n:
                    if self.source.finished:
                        break
                    time.sleep(0.01)
        finally:
            self.source.stop()
            self.source.wait(5.0)
        if callback:
            callback(dict(self.snapshot(), finished=True))

    def snapshot(self) -> dict:
        """For the display: every aircraft; positions as east/north [km] of the receiver, without
        a known place of the first aircraft with a position."""
        from .adsb import east_north_km
        rows = []
        for a in self.aircraft.current(self.now):
            if a.lat is not None and self._centre is None:
                self._centre = (a.lat, a.lon)
            z = {"hex": a.hex, "flight": a.flight, "category": a.category, "ground": a.ground,
                 "alt_ft": a.alt_baro if a.alt_baro is not None else a.alt_geom, "gs_kt": a.gs,
                 "track": a.track, "vert_rate": a.vert_rate, "squawk": a.squawk,
                 "emergency": a.emergency, "nic": a.nic, "nac_p": a.nac_p, "sil": a.sil,
                 "level": a.level, "messages": a.messages, "adsb": a.adsb,
                 "age_s": self.now - a.seen, "lost": self.aircraft.lost(a, self.now),
                 "degraded": self._degraded(a) or self.aircraft.lost(a, self.now)}
            if a.lat is not None:
                z["age_pos_s"] = self.now - a.seen_pos
                z["en"] = east_north_km(a.lat, a.lon, *self._centre)
                z["trail"] = [east_north_km(la, lo, *self._centre) for _, la, lo in list(a.trail)]
                z["distance"] = self.aircraft.distance_bearing(a)
            rows.append(z)
        q = self.assessment
        return {"t": self.now, "aircraft": rows, "messages": self.aircraft.messages, "rate": self.rate,
                "range_km": self.aircraft.range_km, "reach": self.aircraft.reach.tolist(),
                "good": self.demod.good, "unreadable": self.demod.unreadable, "own_place": self.aircraft.ref is not None,
                "load": 100 * self.busy / max(self.now, 1e-3), "noise": self.noise,
                "clipped": self.clipped, "dropped_s": self.source.dropped / self.fs,
                "error": self.source.error, "finished": False,
                "gnss": q.jam_text if q else "", "gnss_level": q.jam_level if q else 0}

    @staticmethod
    def _degraded(a: Aircraft) -> bool:
        from .adsb import NACP_OK, NIC_OK
        return a.adsb and ((a.nic is not None and a.nic < NIC_OK) or
                           (a.nac_p is not None and a.nac_p < NACP_OK))


class Tracks:
    """The paths of all aircraft of a run, from the readsb format, for a file with places and
    heights. Kept apart from Aircrafts, which forgets aircraft no longer heard."""
    STEP_S, GAP_S, MAX_POINTS = 4.0, 60.0, 5000

    def __init__(self):
        self.all: Dict[str, dict] = {}

    def add(self, data: Optional[dict]) -> None:
        for a in (data or {}).get("aircraft", ()):
            if "lat" not in a or "gpsOkBefore" in a:
                continue
            t = data["now"] - a["seen_pos"]
            z = self.all.setdefault(a["hex"], {"flight": "", "points": []})
            z["flight"] = a.get("flight") or z["flight"]
            p = z["points"]
            if (p and t - p[-1][0] < self.STEP_S) or len(p) >= self.MAX_POINTS:
                continue
            alt = a.get("alt_baro", a.get("alt_geom"))
            p.append((t, a["lat"], a["lon"], 0.0 if alt == "ground" else None if alt is None
                      else alt * FT))

    def __len__(self) -> int:
        return sum(len(z["points"]) > 1 for z in self.all.values())

    def kml(self) -> str:
        """For Google Earth and similar programs; a path is split where nothing was heard for
        GAP_S. Height: barometric (standard pressure), shown as height above sea level."""
        from xml.sax.saxutils import escape
        utc = lambda t: time.strftime("%Y-%m-%d %H:%M:%S UTC", time.gmtime(t))      # noqa: E731
        out = ['<?xml version="1.0" encoding="UTF-8"?>',
               '<kml xmlns="http://www.opengis.net/kml/2.2"><Document>',
               "<name>Aircraft received with GNSS-Lab</name>"]
        for address, z in sorted(self.all.items()):
            p = z["points"]
            if len(p) < 2:
                continue
            parts = [[p[0]]]
            for q in p[1:]:
                if q[0] - parts[-1][-1][0] > self.GAP_S:
                    parts.append([])
                parts[-1].append(q)
            colour = "ff%02x%02x%02x" % tuple(80 + int(address[i:i + 2], 16) * 175 // 255
                                              for i in (4, 2, 0))
            out.append(f"<Placemark><name>{escape(z['flight'] or address)}</name><description>"
                       f"{address}, {utc(p[0][0])} to {utc(p[-1][0])}</description><Style><LineStyle>"
                       f"<color>{colour}</color><width>2</width></LineStyle></Style><MultiGeometry>")
            for q in parts:
                if len(q) > 1:
                    h = next((x[3] for x in q if x[3] is not None), 0.0)
                    c = []
                    for _, lat, lon, alt in q:
                        h = h if alt is None else alt
                        c.append(f"{lon:.5f},{lat:.5f},{h:.0f}")
                    out.append("<LineString><altitudeMode>absolute</altitudeMode><coordinates>"
                               + " ".join(c) + "</coordinates></LineString>")
            out.append("</MultiGeometry></Placemark>")
        return "\n".join(out + ["</Document></kml>", ""])


def _moved(a: dict, seconds: float) -> Tuple[float, float]:
    """Position of an aircraft (readsb record) after some seconds on its course."""
    d = (a.get("gs") or 0.0) * KT * seconds / 6_371_000.0
    w = math.radians(a.get("track") or 0.0)
    return (a["lat"] + math.degrees(d * math.cos(w)),
            a["lon"] + math.degrees(d * math.sin(w) / math.cos(math.radians(a["lat"]))))


def compare(own: dict, online: dict, ref: Tuple[float, float], now: float) -> dict:
    """The aircraft received here against those an online network knows (both readsb format; now:
    computer time). Counted are only aircraft above our horizon: from 10 m above ground, by their
    height. Returns heard and all of them, those missing here and the offsets of the positions."""
    t_own, t_net = own["now"], online["now"] / 1000.0 if online["now"] > 1e11 else online["now"]
    here = {a["hex"]: a for a in own.get("aircraft", []) if "lat" in a}
    heard, missing, offsets = 0, [], []
    for a in online.get("ac", online.get("aircraft")) or []:
        alt = a.get("alt_geom", a.get("alt_baro"))
        if a.get("type") != "adsb_icao" or a.get("lat") is None or a.get("lon") is None \
                or not isinstance(alt, (int, float)) or a.get("seen_pos", 99) > 30:
            continue
        t = t_net - a["seen_pos"]
        lat, lon = _moved(a, now - t)
        d = distance_km(lat, lon, *ref)
        if d > 4.12 * (math.sqrt(max(alt * FT, 0.0)) + math.sqrt(10.0)):
            continue
        k = here.get(str(a["hex"]).lower())
        if k is None:
            missing.append({"hex": a["hex"], "flight": str(a.get("flight", "")).strip(), "lat": lat,
                            "lon": lon, "track": a.get("track"), "alt_ft": alt, "distance": d})
            continue
        heard += 1
        t_k = t_own - k["seen_pos"]
        if abs(t_k - t) < 60.0:
            offsets.append(distance_km(*_moved(a, t_k - t), k["lat"], k["lon"]))
    return {"heard": heard, "n": heard + len(missing), "missing": missing, "offsets_km": offsets}


# ---------------------------------------------------------------------------
# In a process of its own
# ---------------------------------------------------------------------------
def _work(conn, spec: tuple, ref) -> None:
    """The process: a Receiver that sends its state every second until told to stop."""
    import signal
    import threading
    from . import live
    try:
        signal.signal(signal.SIGINT, signal.SIG_IGN)      # Ctrl+C: the first process ends us
    except (ValueError, OSError):                         # pragma: no cover
        pass
    stop, error = threading.Event(), None

    def listen():                                         # a message or the end of the other side
        try:
            conn.recv()
        except (EOFError, OSError):
            pass
        stop.set()
    threading.Thread(target=listen, daemon=True).start()

    def send(z):
        try:
            conn.send(("state", z, rx.aircraft.readsb(rx.now, rx.clock)))
        except OSError:
            stop.set()
    try:
        rx = Receiver(live._build_source(spec, process=True), ref)
        rx.run(stop, send)
        error = rx.source.error
    except Exception as e:                                # noqa: BLE001 - reported
        error = f"{type(e).__name__}: {e}"
    try:
        conn.send(("end", error))
        conn.close()
    except OSError:
        pass


class Reception:
    """A Receiver in a process of its own, so that a GNSS live run in this one is not slowed down.
    `state` (as Receiver.snapshot) and `data` (readsb format) are the newest ones; data is
    None before the first and after the end."""

    def __init__(self, source, ref: Optional[Tuple[float, float]] = None):
        from . import live
        self._spec, self._ref = live._source_spec(source), ref
        self.serial = getattr(getattr(source, "par", None), "serial", None)
        self.state: Optional[dict] = None
        self.data: Optional[dict] = None
        self.error: Optional[str] = None
        self._conn = self.proc = None
        self._stopping = False

    def start(self) -> None:
        import atexit
        import multiprocessing as mp
        import threading
        ctx = mp.get_context("spawn")
        self._conn, child = ctx.Pipe()
        # not a daemon: it starts the process that reads the HackRF
        self.proc = ctx.Process(target=_work, args=(child, self._spec, self._ref), daemon=False,
                                name="gnsslab-aircraft")
        self.proc.start()
        child.close()
        atexit.register(self.stop)       # before multiprocessing waits for its children
        self._thread = threading.Thread(target=self._receive, daemon=True)
        self._thread.start()

    def _receive(self) -> None:
        ended = False
        try:
            while not ended:
                m = self._conn.recv()
                if m[0] == "state":
                    self.state, self.data = m[1], m[2]
                else:
                    ended, self.error = True, m[1]
        except (EOFError, OSError):
            if not self._stopping:
                self.error = "the process of the aircraft reception ended unexpectedly"
        self.data = None

    @property
    def running(self) -> bool:
        return self.proc is not None and self._thread.is_alive()

    def stop(self) -> None:
        if self.running and not self._stopping:
            self._stopping = True
            try:
                self._conn.send("stop")
            except OSError:
                pass

    def wait(self, timeout: float = 10.0) -> None:
        import atexit
        if self.proc is None:
            return
        self._thread.join(timeout)
        self.proc.join(timeout)
        if self.proc.is_alive():                 # pragma: no cover - did not listen
            self.proc.terminate()
        atexit.unregister(self.stop)

    def run(self, stop, callback=None) -> None:
        """As Receiver.run: until stopped or the source ends."""
        self.start()
        shown = None
        while self.running and not stop.is_set():
            if callback and self.state is not shown:
                shown = self.state
                callback(shown)
            time.sleep(0.05)
        self.stop()
        self.wait()
        if callback:
            callback(dict(self.state or {}, finished=True, error=self.error))


# ---------------------------------------------------------------------------
# Synthetic signals (files only)
# ---------------------------------------------------------------------------
def _put(b: np.ndarray, first: int, n: int, v: int) -> None:
    for i in range(n):
        b[first - 1 + i] = v >> (n - 1 - i) & 1


def squitter(icao: int, me: np.ndarray) -> np.ndarray:
    """DF 17 with its CRC."""
    b = np.zeros(LONG, dtype=np.uint8)
    _put(b, 1, 5, 17)
    _put(b, 6, 3, 5)
    _put(b, 9, 24, icao)
    b[32:88] = me
    _put(b, 89, 24, int(crc(b)))
    return b


def me_ident(flight: str) -> np.ndarray:
    me = np.zeros(56, dtype=np.uint8)
    _put(me, 1, 5, 4)
    _put(me, 6, 3, 3)
    for i, c in enumerate(f"{flight:<8.8}"):
        _put(me, 9 + 6 * i, 6, CHARSET.index(c))
    return me


def me_position(lat: float, lon: float, alt_ft: float, odd: int, tc: int = 11) -> np.ndarray:
    me = np.zeros(56, dtype=np.uint8)
    _put(me, 1, 5, tc)
    n = int(round((alt_ft + 1000) / 25))
    _put(me, 9, 12, (n >> 4) << 5 | 1 << 4 | n & 15)
    me[21] = odd
    y, x = cpr_encode(lat, lon, odd)
    _put(me, 23, 17, y)
    _put(me, 40, 17, x)
    return me


def me_velocity(gs_kt: float, track: float, vert_rate: float) -> np.ndarray:
    me = np.zeros(56, dtype=np.uint8)
    _put(me, 1, 5, 19)
    _put(me, 6, 3, 1)
    e, n = gs_kt * math.sin(math.radians(track)), gs_kt * math.cos(math.radians(track))
    me[13], me[24], me[36] = e < 0, n < 0, vert_rate < 0
    _put(me, 15, 10, int(round(abs(e))) + 1)
    _put(me, 26, 10, int(round(abs(n))) + 1)
    _put(me, 38, 9, int(round(abs(vert_rate) / 64)) + 1)
    return me


def me_status(nac_p: int = 9, sil: int = 3, version: int = 2) -> np.ndarray:
    me = np.zeros(56, dtype=np.uint8)
    _put(me, 1, 5, 31)
    _put(me, 41, 3, version)
    _put(me, 45, 4, nac_p)
    _put(me, 51, 2, sil)
    return me


def waveform(bits: np.ndarray, frac: float = 0.0, fs: float = FS) -> np.ndarray:
    """Amplitude 0 … 1 of a message at the sample rate, begun `frac` samples after the first one."""
    n = int(round((DATA_US + len(bits)) * fs * 1e-6)) + 2
    starts = np.concatenate([PULSES, DATA_US + np.arange(len(bits)) + 0.5 * (1 - bits.astype(float))])
    a = starts * fs * 1e-6 + frac
    b = a + 0.5e-6 * fs
    k = np.arange(n)
    # share of every sample interval covered by pulses
    cover = np.clip(np.minimum(b[:, None], k + 1) - np.maximum(a[:, None], k), 0, None)
    return cover.sum(axis=0).clip(0, 1).astype(np.float32)


@dataclass
class Flight:
    """A synthetic aircraft on a straight course."""
    icao: int
    flight: str
    lat: float
    lon: float
    alt_ft: float = 35000.0
    gs_kt: float = 450.0
    track: float = 90.0
    vert_rate: float = 0.0
    snr_db: float = 20.0                 # pulse power over the noise power
    tc: int = 11
    nac_p: int = 9
    lost_s: Optional[float] = None       # from then on it reports that it has no position

    def at(self, t: float) -> Tuple[float, float, float]:
        d = self.gs_kt * KT * t
        lat = self.lat + math.degrees(d * math.cos(math.radians(self.track)) / 6_371_000.0)
        lon = self.lon + math.degrees(d * math.sin(math.radians(self.track)) / 6_371_000.0
                                      / math.cos(math.radians(self.lat)))
        return lat, lon, self.alt_ft + self.vert_rate * t / 60.0


def example_flights(lat: float, lon: float, n: int = 8, seed: int = 1) -> List[Flight]:
    """n invented aircraft around a point (addresses and call signs are made up)."""
    g = np.random.default_rng(seed)
    out = []
    for i in range(n):
        d, az = g.uniform(15, 200), g.uniform(0, 2 * math.pi)
        out.append(Flight(icao=0xF00001 + i, flight=f"TEST{i + 1:02d}",
                          lat=lat + math.degrees(d * math.cos(az) / 6371.0),
                          lon=lon + math.degrees(d * math.sin(az) / 6371.0 / math.cos(math.radians(lat))),
                          alt_ft=float(25 * round(g.uniform(3000, 40000) / 25)),
                          gs_kt=float(g.uniform(180, 480)), track=float(g.uniform(0, 360)),
                          vert_rate=float(64 * g.integers(-20, 21)), snr_db=float(32 - 20 * math.log10(max(d, 15) / 15))))
    return out


def schedule(flights: Sequence[Flight], duration: float, seed: int = 1
             ) -> List[Tuple[float, Flight, np.ndarray]]:
    """(time, aircraft, message): position and velocity twice a second, call sign and status rarer."""
    g = np.random.default_rng(seed)
    out = []
    for f in flights:
        for kind, period in (("pos", 0.5), ("vel", 0.5), ("ident", 5.0), ("status", 2.5)):
            t, k = float(g.uniform(0, min(period, 1.0))), 0
            while t < duration - 2e-4:
                if kind == "pos":
                    me = me_position(*f.at(t), k % 2, f.tc)
                    if f.lost_s is not None and t >= f.lost_s:
                        me[:] = 0
                elif kind == "vel":
                    me = me_velocity(f.gs_kt, f.track, f.vert_rate)
                else:
                    me = me_ident(f.flight) if kind == "ident" else me_status(f.nac_p)
                out.append((t, f, squitter(f.icao, me)))
                t, k = t + period + float(g.uniform(-0.1, 0.1)), k + 1
    return sorted(out, key=lambda x: x[0])


def synth(flights: Sequence[Flight], duration: float, fs: float = FS, seed: int = 1,
          noise: float = 0.03, block: int = 1 << 20) -> Iterable[np.ndarray]:
    """Samples (complex, full scale 1) block by block: the messages of the aircraft in noise."""
    g = np.random.default_rng(seed)
    todo = schedule(flights, duration, seed)
    total = int(duration * fs)
    tail = np.zeros(0, dtype=np.complex64)
    j = 0
    for a in range(0, total, block):
        n = min(block, total - a)
        x = np.zeros(n + 1024, dtype=np.complex64)
        x[:tail.size] += tail
        while j < len(todo) and todo[j][0] * fs < a + n:
            t, f, bits = todo[j]
            j += 1
            s = t * fs
            w = waveform(bits, s - math.floor(s), fs)
            amp = noise * math.sqrt(2) * 10 ** (f.snr_db / 20)
            # transponders may be off by 1 MHz; the phase does not matter
            df = 2 * math.pi * ((f.icao * 7919) % 1000 - 500) * 1e3 / fs
            k = math.floor(s) - a
            x[k:k + w.size] += amp * w * np.exp(1j * (g.uniform(0, 6.28) + df * np.arange(w.size)))
        tail = x[n:].copy()
        yield x[:n] + noise * (g.standard_normal(n) + 1j * g.standard_normal(n)).astype(np.complex64)


def synth_file(path: str, flights: Sequence[Flight], duration: float, fs: float = FS, seed: int = 1
               ) -> None:
    """int8 I/Q as hackrf_transfer writes it. For tests and replay only, never to be transmitted."""
    with open(path, "wb") as fh:
        for x in synth(flights, duration, fs, seed):
            v = np.empty(2 * x.size, dtype=np.float32)
            v[0::2], v[1::2] = x.real, x.imag
            fh.write(np.clip(np.rint(v * 127), -127, 127).astype(np.int8).tobytes())
