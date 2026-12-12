"""Stage 10: the B-CNAV2 navigation message of BeiDou B2a.

Source: BDS-SIS-ICD-B2a-1.0, sections 6 and 7.

Frames. 200 symbols/s; a frame lasts 3 s = 600 symbols:

    preamble 0xE24DE8 (24 symbols, not coded) | 576 symbols: 64-ary LDPC(96,48)

The 288 message bits before coding:

    PRN (6) | message type (6) | SOW (18, × 3 s) | 234 bits of the type | CRC-24Q

The LDPC code is that of B-CNAV1 with its own 48 × 96 parity-check matrix
(section 6.2.2; the ICD's encoding example is reproduced by the tests);
there is no interleaver. SOW is the BDT at the first chip of the frame's
preamble (7.3) – the time mark. The polarity of a tracked signal is unknown
(Costas loop): the preamble tells it.

Message types (figures 6-3 to 6-10): 10 ephemeris I with week and IODE,
11 ephemeris II (10 and 11 are sent one after the other), 30 clock, group
delays and BDGIM ionosphere, 31 clock and reduced almanacs, 32 clock and
EOP, 33 clock, BDT–GNSS offset (BGTO) and a reduced almanac, 34 clock and
BDT–UTC, 40 midi almanac. The data blocks (ephemeris, clock, BDGIM, BGTO,
almanacs, UTC, EOP) have the fields and scale factors of B-CNAV1 – the
orbit is computed as for B1C (bcnav1).

Clock of the single-frequency B2a data user (7.6.2, equation 7-5):
Δt_SV,B2ad = Δt_SV − T_GD,B2ap + ISC_B2ad. The reference of af0 is B3I.
"""

from __future__ import annotations

import math
from dataclasses import dataclass, field
from typing import Dict, List, Optional, Sequence

import numpy as np

from . import bcnav1 as b1
from .bcnav1 import (BDT_GPS_S, BDT_WEEK_OFFSET, BGTO_FIELDS, EOP_FIELDS, IONO_FIELDS,
                     MIDI_FIELDS, MU_BDS, REDUCED_FIELDS, SISAI_OC, SISAI_OE, UTC_FIELDS,
                     _bits, _encode, _parse, _Reader)
from .inav import crc24q

PREAMBLE = np.array([int(c) for c in f"{0xE24DE8:024b}"], dtype=np.uint8)
FRAME_SYMBOLS = 600
FRAME_S = 3.0
MSG_BITS = 288
SYMBOL_MS = 5
WEEK_S = 604800.0
_SC = b1.PI

HEAD = (("prn", 6, False, 1), ("mt", 6, False, 1), ("sow", 18, False, 3))
FLAGS = (("dif_b2a", 1, False, 1), ("sif_b2a", 1, False, 1), ("aif_b2a", 1, False, 1),
         ("sismai", 4, False, 1),
         ("dif_b1c", 1, False, 1), ("sif_b1c", 1, False, 1), ("aif_b1c", 1, False, 1))
HS = (("hs", 2, False, 1),)
EPH1 = (("toe", 11, False, 300), ("sat_type", 2, False, 1),
        ("delta_a", 26, True, 2.0 ** -9), ("a_dot", 25, True, 2.0 ** -21),
        ("delta_n0", 17, True, 2.0 ** -44 * _SC), ("delta_n0_dot", 23, True, 2.0 ** -57 * _SC),
        ("m0", 33, True, 2.0 ** -32 * _SC), ("e", 33, False, 2.0 ** -34),
        ("omega", 33, True, 2.0 ** -32 * _SC))
EPH2 = (("omega0", 33, True, 2.0 ** -32 * _SC), ("i0", 33, True, 2.0 ** -32 * _SC),
        ("omega_dot", 19, True, 2.0 ** -44 * _SC), ("idot", 15, True, 2.0 ** -44 * _SC),
        ("cis", 16, True, 2.0 ** -30), ("cic", 16, True, 2.0 ** -30),
        ("crs", 24, True, 2.0 ** -8), ("crc", 24, True, 2.0 ** -8),
        ("cus", 21, True, 2.0 ** -30), ("cuc", 21, True, 2.0 ** -30))
CLOCK = (("toc", 11, False, 300), ("af0", 25, True, 2.0 ** -34), ("af1", 22, True, 2.0 ** -50),
         ("af2", 11, True, 2.0 ** -66))
IODC = (("iodc", 10, False, 1),)
WNA_TOA = (("wn_a", 13, False, 1), ("toa", 8, False, 2.0 ** 12))


def _rev(n: int):
    return (None, (("rev", n, False, 1),))


# blocks per message type after the head: (key or None = top level, fields)
TYPES = {
    10: ((None, (("wn", 13, False, 1),)), (None, FLAGS), (None, (("iode", 8, False, 1),)),
         (None, EPH1)),
    11: ((None, HS), (None, FLAGS), (None, EPH2)),
    30: ((None, HS), (None, FLAGS), (None, CLOCK), (None, IODC),
         (None, (("tgd_b2ap", 12, True, 2.0 ** -34), ("isc_b2ad", 12, True, 2.0 ** -34))),
         ("iono", IONO_FIELDS), (None, (("tgd_b1cp", 12, True, 2.0 ** -34),)), _rev(33)),
    31: ((None, HS), (None, FLAGS), (None, CLOCK), (None, IODC), (None, WNA_TOA),
         ("reduced", REDUCED_FIELDS), ("reduced", REDUCED_FIELDS), ("reduced", REDUCED_FIELDS),
         _rev(8)),
    32: ((None, HS), (None, FLAGS), (None, CLOCK), (None, IODC), ("eop", EOP_FIELDS), _rev(5)),
    33: ((None, HS), (None, FLAGS), (None, CLOCK), ("bgto", BGTO_FIELDS),
         ("reduced", REDUCED_FIELDS), (None, IODC), (None, WNA_TOA), _rev(16)),
    34: ((None, HS), (None, FLAGS), (None, SISAI_OC), (None, CLOCK), (None, IODC),
         ("utc", UTC_FIELDS), _rev(24)),
    40: ((None, HS), (None, FLAGS), (None, SISAI_OE), (None, SISAI_OC), ("midi", MIDI_FIELDS),
         _rev(39)),
}
for _t, _blocks in TYPES.items():
    assert 30 + sum(n for _, spec in _blocks for _, n, _, _ in spec) == MSG_BITS - 24, _t

NAMES = {10: "ephemeris I", 11: "ephemeris II", 30: "clock, TGD/ISC, BDGIM",
         31: "clock, reduced almanacs", 32: "clock, EOP", 33: "clock, BGTO, almanac",
         34: "clock, BDT–UTC", 40: "midi almanac"}


def parse_message(bits: np.ndarray) -> dict:
    """288 message bits (with CRC) → head and blocks in SI units (π → rad)."""
    r = _Reader(np.asarray(bits))
    f = _parse(r, HEAD)
    for key, spec in TYPES.get(f["mt"], ()):
        v = _parse(r, spec)
        if key is None:
            f.update(v)
        elif key == "reduced":
            f.setdefault("reduced", []).append(v)
        else:
            f[key] = v
    return f


def encode_message(values: dict) -> np.ndarray:
    """288 message bits with CRC, inverse of parse_message."""
    b = _encode(values, HEAD)
    red = list(values.get("reduced") or [])
    for key, spec in TYPES[values["mt"]]:
        if key is None:
            v = values
        elif key == "reduced":
            v = red.pop(0) if red else {}
        else:
            v = values.get(key) or {}
        b += _encode({k: v[k] for k, *_ in spec if k in v}, spec)
    b += [(crc24q(b) >> (23 - i)) & 1 for i in range(24)]
    return np.array(b, dtype=np.int8)


def frame_symbols(values: dict) -> np.ndarray:
    """600 transmitted symbol bits: preamble + LDPC code word."""
    return np.concatenate([PREAMBLE, b1.ldpc_encode(encode_message(values))]).astype(np.int8)


def _crc_ok(bits: np.ndarray) -> bool:
    return crc24q(bits[:MSG_BITS - 24]) == _bits(bits, MSG_BITS - 24, 24)


# ---------------------------------------------------------------------------
# decoder
# ---------------------------------------------------------------------------
@dataclass
class Frame:
    symbol: int
    period: int                     # code period of the first preamble chip
    sample: float
    fields: dict
    sow: float                      # BDT second of week at the frame start


@dataclass
class Bcnav2Channel:
    prn: int
    symbols: int = 0
    frames: List[Frame] = field(default_factory=list)
    failed: int = 0                 # preambles without a valid code word / CRC
    ephemeris: Optional[dict] = None
    iono: Optional[dict] = None     # BDGIM α1–α9 (type 30)
    bgto: Dict[int, dict] = field(default_factory=dict)
    utc: Optional[dict] = None
    week: Optional[int] = None      # BDT week
    note: str = ""
    system: str = "b2a"
    almanac: Dict[int, dict] = field(default_factory=dict)

    def counts(self) -> Dict[int, int]:
        out: Dict[int, int] = {}
        for f in self.frames:
            out[f.fields["mt"]] = out.get(f.fields["mt"], 0) + 1
        return out

    def time_mark(self) -> Optional[dict]:
        """Code period ↔ transmit time as GPS second of week (a frame start)."""
        if not self.frames:
            return None
        f = self.frames[0]
        return {"period": f.period, "tow_s": (f.sow + BDT_GPS_S) % WEEK_S, "sample": f.sample}

    def as_dict(self) -> dict:
        return {"prn": self.prn, "system": "b2a", "symbols": self.symbols,
                "frames": [{"period": f.period, "type": f.fields["mt"], "sow": f.sow}
                           for f in self.frames],
                "failed": self.failed, "counts": self.counts(), "week": self.week,
                "time_mark": self.time_mark(), "ephemeris": self.ephemeris, "iono": self.iono,
                "bgto": self.bgto, "utc": self.utc, "note": self.note}


def soft_symbols(track):
    """5-ms soft symbols (sum of the prompt I, secondary code wiped) from the
    PLL part of a track, and the code period of each."""
    from .tracking import MODE_PLL
    d = track.data
    ip = np.asarray(d["ip"], dtype=np.float64)
    mode = np.asarray(d["mode"])
    if track.bit_boundary is None:
        return np.zeros(0), np.zeros(0, dtype=np.int64)
    n = SYMBOL_MS
    first = np.arange(track.bit_boundary, len(ip) - n + 1, n)
    ok = np.array([bool((mode[i:i + n] == MODE_PLL).all()) for i in first], dtype=bool)
    first = first[ok] if len(first) else first
    sym = np.array([ip[i:i + n].sum() for i in first])
    good = np.isfinite(sym)
    return sym[good], first[good]


def decode_frames(soft: np.ndarray):
    """[(symbol index, message bits)] of frames whose preamble (at most two
    symbols wrong, either polarity), LDPC parity and CRC are right; and the
    number of preambles that failed."""
    pat = 1.0 - 2.0 * PREAMBLE
    hard = np.sign(soft)
    out, failed = [], 0
    i = 0
    while i <= len(soft) - FRAME_SYMBOLS:
        m = float(hard[i:i + PREAMBLE.size] @ pat)
        if abs(m) < PREAMBLE.size - 4:
            i += 1
            continue
        s = soft[i + PREAMBLE.size:i + FRAME_SYMBOLS] * (-1.0 if m < 0 else 1.0)
        bits = b1._repair(s, 96)
        if bits is not None and _crc_ok(bits[:MSG_BITS]):
            out.append((i, bits[:MSG_BITS]))
            i += FRAME_SYMBOLS
        else:
            failed += 1
            i += 1
    return out, failed


def decode_track(track) -> Bcnav2Channel:
    soft, first = soft_symbols(track)
    ch = Bcnav2Channel(prn=track.prn, symbols=len(soft))
    if len(soft) < FRAME_SYMBOLS:
        ch.note = "too few symbols (a frame takes 3 s)"
        return ch
    k0 = getattr(track, "k0", 0)
    samples = np.asarray(track.data["sample"], dtype=np.float64)
    frames, ch.failed = decode_frames(soft)
    for i, bits in frames:
        if np.any(np.diff(first[i:i + FRAME_SYMBOLS]) != SYMBOL_MS):
            continue
        f = parse_message(bits)
        if f["prn"] != track.prn:
            continue
        ch.frames.append(Frame(i, int(first[i]) + k0, float(samples[first[i]]), f, f["sow"]))
    assemble(ch)
    return ch


def assemble(ch: Bcnav2Channel) -> None:
    """Ephemeris from a type 10 followed by a type 11, the clock of a type
    30–34 with IODC matching the IODE (8 LSBs), group delays from type 30."""
    eph10 = eph11 = None
    pairs = []
    clocks, gd = [], None
    for f in ch.frames:
        v = f.fields
        mt = v["mt"]
        if mt == 10:
            eph10 = f
            ch.week = v["wn"]
        elif mt == 11 and eph10 is not None and abs(f.sow - eph10.sow - FRAME_S) < 0.5:
            pairs.append((eph10.fields, v))
        if 30 <= mt <= 34:
            clocks.append(v)
        if mt == 30:
            gd = v
            ch.iono = dict(v["iono"], sow=f.sow)
        if mt == 33 and v["bgto"]["gnss"]:
            ch.bgto[v["bgto"]["gnss"]] = v["bgto"]
        if mt == 34:
            ch.utc = v["utc"]
        if mt == 40 and v["midi"]["prn"]:
            ch.almanac[v["midi"]["prn"]] = b1.almanac_from_midi(v["midi"])
    if not ch.frames:
        ch.note = "no frame with a valid CRC" + (f" ({ch.failed} failed)" if ch.failed else "")
        return
    if not pairs:
        ch.note = "ephemeris incomplete (types 10 + 11 not received one after the other)"
        return
    e10, e11 = pairs[-1]
    clk = next((c for c in reversed(clocks) if c["iodc"] & 0xFF == e10["iode"]), None)
    if clk is None:
        ch.note = "no clock (types 30–34) with an IODC matching the IODE"
        return
    e = {k: v for k, v in e10.items() if k not in ("mt", "sow", "prn")}
    e.update({k: v for k, v in e11.items() if k not in ("mt", "sow", "prn")})
    e.update({k: clk[k] for k in ("toc", "af0", "af1", "af2", "iodc")})
    e["tgd_b2ap"] = (gd or {}).get("tgd_b2ap", 0.0)
    e["isc_b2ad"] = (gd or {}).get("isc_b2ad", 0.0)
    e["tgd"] = e["tgd_b2ap"] - e["isc_b2ad"]
    e["week"] = e["wn"] + BDT_WEEK_OFFSET
    e["health"] = int(e11.get("hs", 0))
    e["mu"] = MU_BDS
    e["system"] = "b2a"
    e["prn"] = ch.prn
    e["sqrt_a"] = float(np.sqrt(b1.A_REF.get(e["sat_type"], b1.A_REF[3]) + e["delta_a"]))
    ch.ephemeris = e
    ch.note = "ephemeris complete" + ("" if gd else "; no type 30: TGD/ISC set to 0")


def decode(tracks: Sequence) -> List[Bcnav2Channel]:
    return [decode_track(tr) for tr in tracks]


# ---------------------------------------------------------------------------
# orbit and clock
# ---------------------------------------------------------------------------
def satellite_position(eph: dict, t_bdt: float) -> np.ndarray:
    return b1.satellite_position(eph, t_bdt)


def clock_correction(eph: dict, t_bdt: float, with_tgd: bool = True) -> float:
    """Δt_SV [s] of the B2a data pseudorange (equation 7-5), relativistic term incl."""
    d = b1.clock_correction(dict(eph, tgd_b1cp=0.0), t_bdt)
    return d - (eph["tgd_b2ap"] - eph["isc_b2ad"] if with_tgd else 0.0)


# ---------------------------------------------------------------------------
# encoder for synthetic signals
# ---------------------------------------------------------------------------
SCHEDULE = (10, 11, 30, 33, 10, 11, 30, 34)   # message types in turn (real satellites vary)
EXAMPLE_ISC = 0.5e-9


def _raw_example(prn: int, toe: float, week_bdt: int) -> dict:
    e = b1.example_ephemeris(prn, toe, week_bdt)
    e["isc_b2ad"] = EXAMPLE_ISC
    return e


def example_bgto(week_bdt: int, sow: float) -> dict:
    return {"gnss": 1, "wn0": week_bdt % 8192, "t0": int(sow) // 16 * 16 % 65536 // 16 * 16,
            "a0": 0.0, "a1": 0.0, "a2": 0.0}


def message_values(mt: int, prn: int, sow: float, eph: dict, week_bdt: int) -> dict:
    v = dict(eph, mt=mt, prn=prn, sow=sow, wn=week_bdt, hs=0)
    v["iono"] = b1.EXAMPLE_BDGIM
    v["utc"] = b1.EXAMPLE_UTC
    v["bgto"] = example_bgto(week_bdt, sow)
    return v


def example_ephemeris(prn: int, toe: float, week_bdt: int) -> dict:
    """The example orbit as the decoder delivers it (quantised by the fields)."""
    raw = _raw_example(prn, toe, week_bdt)
    ch = Bcnav2Channel(prn=prn)
    for j, mt in enumerate((10, 11, 30)):
        f = parse_message(encode_message(message_values(mt, prn, toe + 3 * j, raw, week_bdt)))
        ch.frames.append(Frame(0, 0, 0.0, f, toe + 3 * j))
    assemble(ch)
    return ch.ephemeris


def encode_symbols(prn: int, week: int, tow_gps: float, n_symbols: int):
    """±1 data symbols (logic 0 → +1) from the frame in progress at GPS time
    tow_gps, and the lead [ms] from that frame's start to tow_gps."""
    from .navigation import toe_for
    sow = (tow_gps - BDT_GPS_S) % WEEK_S
    week_bdt = week - BDT_WEEK_OFFSET
    k = int(math.floor(sow / FRAME_S))
    lead = int(round((sow - k * FRAME_S) * 1000))
    eph = _raw_example(prn, toe_for(sow), week_bdt)
    out: List[np.ndarray] = []
    need = n_symbols + lead // SYMBOL_MS + 1
    while len(out) * FRAME_SYMBOLS < need:
        mt = SCHEDULE[k % len(SCHEDULE)]
        out.append(frame_symbols(message_values(mt, prn, (k * FRAME_S) % WEEK_S, eph, week_bdt)))
        k += 1
    return (1.0 - 2.0 * np.concatenate(out)).astype(np.float32), lead
