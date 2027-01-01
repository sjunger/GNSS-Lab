"""BeiDou D2 navigation message of the GEO satellites on B1I – BETA.

**Beta.** From Central Europe no BeiDou GEO is received (only C05 reaches
about 14° elevation). The decoder is checked against the bit allocation of
BDS-SIS-ICD-B1I-3.0 (section 5.3, figures 5-14 to 5-18), its own encoder,
synthetic signals and one real recording: 60 s from Shanghai, 28 August
2017 (ION GNSS SDR sample data, see docs/stage7_beidou.md). All five GEOs
C01–C05 were decoded there. Users in Asia and the Pacific, where the GEOs
stand high, can confirm it over longer times.

D2 (ICD 5.3): 500 bit/s, one bit = 2 code periods, no Neumann-Hoffman
code. Subframe = 300 bits (0.6 s) with the same word structure, preamble
and BCH(15,11) coding as D1 (gnsslab/d1nav.py); frame = 5 subframes (3 s);
superframe = 120 frames (6 min). The SOW of all five subframes refers to
the first preamble bit of subframe 1 of the frame (ICD 5.3.3.1).

- Subframe 1, pages 1–10 (Pnum1): basic navigation information of the
  broadcasting satellite (clock, Klobuchar α/β, ephemeris); long fields are
  split over two pages. Only the 150 MSBs are used, the rest is reserved.
- Subframes 2–4, pages 1–6 (Pnum2 in subframe 2; 18 s cycle): integrity and
  differential corrections of the BDS satellites – the equivalent clock
  correction Δt (added to the B1I pseudorange, 0.1 m), UDREI and RURAI.
  The satellites with corrections are flagged in BDID1–63; their values are
  listed in ascending order of the SV ID.
- Subframe 5, pages 1–13 and 61–73: ionospheric grid (320 points of
  5° × 2.5°, 70–145° E, 7.5–55° N), vertical delay on B1I and GIVEI; pages
  37–60/95–100 almanac, 35, 36 and 116 health of every satellite, page 102 UTC parameters.

The fields of a subframe are given in the order of its 224 information
bits (without the BCH parity), as for D1.
"""

from __future__ import annotations

import math
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np

from . import b1i
from .d1nav import (_HEAD, ALMANAC, BDT_GPS_S, BDT_WEEK_OFFSET, HEALTH_7, HEALTH_8, HEALTH_24,
                    INFO_BITS, MU_BDS, PAGE_HEAD, PI, PREAMBLE, SUBFRAME_BITS, UTC_PAGE,
                    D1Channel, D1Subframe, decode_subframe, encode_subframe, health_words,
                    read_fields, write_fields)

BETA_NOTE = "D2 decoder (GEO) is beta – checked with one real recording (Shanghai, 2017)"
BIT_PERIODS = 2                    # code periods per D2 bit
BIT_RATE = 500
FRAME_S = 3
PAGES = 10
D2_HEAD = _HEAD + [("pnum", 4, False, 1)]
_P = 2.0 ** -31 * PI
# fields of subframe 1 per page (name, bits, signed, scale); "…_msb"/"…_lsb" are
# the two parts of a split field, combined in _assemble
SF1_PAGES: Dict[int, list] = {
    1: [("sat_h1", 1, False, 1), ("aodc", 5, False, 1), ("urai", 4, False, 1),
        ("wn", 13, False, 1), ("toc", 17, False, 8), ("tgd1", 10, True, 1e-10),
        ("tgd2", 10, True, 1e-10)],
    2: [("alpha0", 8, True, 2.0 ** -30), ("alpha1", 8, True, 2.0 ** -27),
        ("alpha2", 8, True, 2.0 ** -24), ("alpha3", 8, True, 2.0 ** -24),
        ("beta0", 8, True, 2.0 ** 11), ("beta1", 8, True, 2.0 ** 14),
        ("beta2", 8, True, 2.0 ** 16), ("beta3", 8, True, 2.0 ** 16)],
    3: [("rev3", 38, False, 1), ("af0", 24, True, 2.0 ** -33), ("af1_msb", 4, False, 1)],
    4: [("af1_lsb", 18, False, 1), ("af2", 11, True, 2.0 ** -66), ("aode", 5, False, 1),
        ("delta_n", 16, True, 2.0 ** -43 * PI), ("cuc_msb", 14, False, 1)],
    5: [("cuc_lsb", 4, False, 1), ("m0", 32, True, _P), ("cus", 18, True, 2.0 ** -31),
        ("e_msb", 10, False, 1)],
    6: [("e_lsb", 22, False, 1), ("sqrt_a", 32, False, 2.0 ** -19), ("cic_msb", 10, False, 1)],
    7: [("cic_lsb", 8, False, 1), ("cis", 18, True, 2.0 ** -31), ("toe", 17, False, 8),
        ("i0_msb", 21, False, 1)],
    8: [("i0_lsb", 11, False, 1), ("crc", 18, True, 2.0 ** -6), ("crs", 18, True, 2.0 ** -6),
        ("omega_dot_msb", 19, False, 1)],
    9: [("omega_dot_lsb", 5, False, 1), ("omega0", 32, True, _P), ("omega_msb", 27, False, 1)],
    10: [("omega_lsb", 5, False, 1), ("idot", 14, True, 2.0 ** -43 * PI)],
}
# split fields: name → (bits MSB part, bits LSB part, signed, scale)
SPLIT = {"af1": (4, 18, True, 2.0 ** -50), "cuc": (14, 4, True, 2.0 ** -31),
         "e": (10, 22, False, 2.0 ** -33), "cic": (10, 8, True, 2.0 ** -31),
         "i0": (21, 11, True, _P), "omega_dot": (19, 5, True, 2.0 ** -43 * PI),
         "omega": (27, 5, True, _P)}

for _p, _t in SF1_PAGES.items():
    assert sum(f[1] for f in D2_HEAD + _t) <= INFO_BITS, _p

# ---- subframes 2–4: integrity and differential corrections (ICD figures 5-15 to 5-17)
_U = [("udrei%d" % k, 4, False, 1) for k in range(1, 25)]
_DT = 0.1                                          # Δt unit [m]
SF2 = _HEAD + [("rev2a", 1, False, 1), ("pnum2", 4, False, 1), ("sath2", 2, False, 1)] + \
    [("bdid%d" % k, 1, False, 1) for k in range(1, 31)] + [("rev2b", 60, False, 1)] + \
    _U[:18] + [("rurai_a", 4, False, 1), ("dt_a", 13, True, _DT)]
SF3 = _HEAD + [("rev3a", 1, False, 1), ("rurai_b", 4, False, 1), ("dt_b", 13, True, _DT),
               ("rurai_c", 4, False, 1), ("dt_c", 13, True, _DT), ("rev3b", 151, False, 1)]
SF4 = _HEAD + [("rev4a", 94, False, 1), ("bdepid", 2, False, 1)] + \
    [("bdid%d" % k, 1, False, 1) for k in range(31, 64)] + _U[18:] + \
    [("rurai_d", 4, False, 1), ("dt_d", 13, True, _DT), ("rev4b", 16, False, 1)]
# ---- subframe 5: ionospheric grid pages (figure 5-18-1 ff.): 13 points of 13 bits
ION_PAGE = PAGE_HEAD + [f for k in range(13) for f in
                        (("dtau%d" % k, 9, False, 0.125), ("givei%d" % k, 4, False, 1))] + \
    [("rev5", 9, False, 1)]
for _t in (SF2, SF3, SF4, ION_PAGE):
    assert sum(f[1] for f in _t) == INFO_BITS, _t[4][0]

DT_NONE = -4096                                    # Δt not available
RURA_M = (0.75, 1.0, 1.25, 1.75, 2.25, 3.0, 3.75, 4.5, 5.25, 6.0, 7.5, 15.0, 50.0, 150.0,
          300.0, math.inf)                         # ICD table 5-24 (99.9 %)
UDRE_M = (1.0, 1.5, 2.0, 3.0, 4.0, 5.0, 6.0, 8.0, 10.0, 15.0, 20.0, 50.0, 100.0, 150.0,
          math.inf, math.inf)                      # table 5-25; 14 not monitored, 15 n/a
GIVE_M = (0.3, 0.6, 0.9, 1.2, 1.5, 1.8, 2.1, 2.4, 2.7, 3.0, 3.6, 4.5, 6.0, 9.0, 15.0, 45.0)
K999 = 3.29                                        # 99.9 % → 1σ
H_IONO_M = 375e3                                   # reference height (ICD 5.3.3.9.1)
DT_TIMEOUT_S = 60.0                                # Δt is updated every 18 s
GRID_TIMEOUT_S = 900.0                             # grid: 6-min cycle


def page_table(pnum: int) -> list:
    return D2_HEAD + SF1_PAGES.get(pnum, [])


def ion_page_igps(pnum: int) -> List[int]:
    """IGP numbers of the 13 grid slots of subframe-5 page pnum (pages 1–13:
    IGP 1–160, pages 61–73: IGP 161–320); empty for other pages."""
    if 1 <= pnum <= 13:
        first, last = (pnum - 1) * 13 + 1, 160
    elif 61 <= pnum <= 73:
        first, last = 160 + (pnum - 61) * 13 + 1, 320
    else:
        return []
    return [i for i in range(first, first + 13) if i <= last]


def igp_position(igp: int) -> Tuple[float, float]:
    """(latitude, longitude) [°] of an IGP (ICD tables 5-27-1/2)."""
    if igp <= 160:
        k = (igp - 1) // 10
        return 5.0 + (igp - k * 10) * 5.0, 70.0 + k * 5.0
    k = (igp - 161) // 10
    return 2.5 + (igp - 160 - k * 10) * 5.0, 70.0 + k * 5.0


IGP_AT = {igp_position(i): i for i in range(1, 321)}


def sf5_table(pnum: int) -> list:
    if ion_page_igps(pnum):
        return ION_PAGE
    if 37 <= pnum <= 60 or 95 <= pnum <= 100 or 103 <= pnum <= 115:
        return ALMANAC
    if pnum == 102:
        return UTC_PAGE
    return {35: HEALTH_7, 36: HEALTH_8, 116: HEALTH_24}.get(pnum, PAGE_HEAD)


def table_for(fra_id: int, info: Sequence[int]) -> list:
    if fra_id == 1:
        return page_table(int(read_fields(info, D2_HEAD)["pnum"]))
    if fra_id == 5:
        return sf5_table(int(read_fields(info, PAGE_HEAD)["pnum"]))
    return {2: SF2, 3: SF3, 4: SF4}[fra_id]


def _join(f: Dict[str, float], name: str) -> float:
    nm, nl, signed, scale = SPLIT[name]
    v = int(f[name + "_msb"]) << nl | int(f[name + "_lsb"])
    n = nm + nl
    if signed and v >> (n - 1):
        v -= 1 << n
    return v * scale


def _split(value: float, name: str) -> Dict[str, int]:
    nm, nl, signed, scale = SPLIT[name]
    n = nm + nl
    v = int(round(value / scale))
    lo, hi = (-(1 << (n - 1)), (1 << (n - 1)) - 1) if signed else (0, (1 << n) - 1)
    v = min(max(v, lo), hi) & ((1 << n) - 1)
    return {name + "_msb": v >> nl, name + "_lsb": v & ((1 << nl) - 1)}


# --------------------------------------------------------------------------- bits, subframes
def bits_from_track(tr):
    """Prompt I of a B1I GEO track summed over 2 code periods (one D2 bit)."""
    from .navigation import BitStream
    from .tracking import MODE_PLL
    d = tr.data
    n = len(d["ip"])
    if tr.bit_boundary is None or n < BIT_PERIODS:
        empty = np.zeros(0)
        return BitStream(tr.prn, empty, empty, empty.astype(np.int64), empty.astype(bool))
    pll = d["mode"] == MODE_PLL
    first = int(np.argmax(pll)) if pll.any() else n
    k0 = first + ((tr.bit_boundary - first) % BIT_PERIODS)
    nb = (n - k0) // BIT_PERIODS
    sl = slice(k0, k0 + nb * BIT_PERIODS)
    ip = d["ip"][sl].astype(np.float64).reshape(nb, BIT_PERIODS)
    ok = pll[sl].reshape(nb, BIT_PERIODS).all(axis=1)
    per = k0 + BIT_PERIODS * np.arange(nb)
    return BitStream(tr.prn, ip.sum(axis=1), d["sample"][per].astype(np.float64), per, ok)


def find_subframes(signs: np.ndarray, periods: np.ndarray, samples: np.ndarray
                   ) -> List[D1Subframe]:
    """D2 subframes in the hard bits: preamble, the next or previous preamble
    300 bits away, FraID 1–5, SOW a multiple of 3 s (the frame start), and the
    frame start (bit − 300·(FraID − 1)) advancing by 3 s per 1500 bits."""
    hard = (signs < 0).astype(np.int8)
    n = len(hard)
    out: List[D1Subframe] = []
    for inv in (False, True):
        h = 1 - hard if inv else hard
        hits = np.flatnonzero((np.lib.stride_tricks.sliding_window_view(h, 11)
                               == PREAMBLE).all(axis=1)) if n >= 11 else []
        for i in hits:
            i = int(i)
            if i > n - SUBFRAME_BITS:
                continue
            nxt, prv = i + SUBFRAME_BITS, i - SUBFRAME_BITS
            if not ((nxt + 11 <= n and np.array_equal(h[nxt:nxt + 11], PREAMBLE)) or
                    (prv >= 0 and np.array_equal(h[prv:prv + 11], PREAMBLE))):
                continue
            info, fixed = decode_subframe(h[i:i + SUBFRAME_BITS])
            head = read_fields(info, _HEAD)
            fra = int(head["fra_id"])
            if not 1 <= fra <= 5 or head["sow"] >= 604800 or head["sow"] % FRAME_S:
                continue
            f = read_fields(info, table_for(fra, info))
            if fra == 1 and not 1 <= f["pnum"] <= PAGES:
                continue
            out.append(D1Subframe(i, int(periods[i]), float(samples[i]), inv, fra,
                                  int(head["sow"]), fixed, f))
    out.sort(key=lambda s: s.bit)
    if out:
        good = max((False, True), key=lambda v: sum(s.inverted == v for s in out))
        out = [s for s in out if s.inverted == good]
    per_frame = BIT_RATE * FRAME_S

    def start(s):                                  # first bit of the frame
        return s.bit - SUBFRAME_BITS * (s.fra_id - 1)

    if len(out) > 1:
        ref = max(out, key=lambda s: sum(
            (t.sow - s.sow) % 604800 == FRAME_S * ((start(t) - start(s)) // per_frame)
            for t in out))
        out = [s for s in out
               if (start(s) - start(ref)) % per_frame == 0 and (s.sow - ref.sow) % 604800 ==
               (FRAME_S * ((start(s) - start(ref)) // per_frame)) % 604800]
    return out


def assemble(ch: D1Channel) -> None:
    """Ephemeris, clock and Klobuchar parameters from the subframe-1 pages of 10
    consecutive frames (pages in any rotation, e.g. 3…10, 1, 2; the newest
    complete window); UTC parameters from subframe 5 page 102."""
    sf1 = [s for s in ch.subframes if s.fra_id == 1]
    by_sow = {s.sow: s for s in sf1}
    for s in sorted(sf1, key=lambda x: -x.sow):
        pages = {}
        for k in range(PAGES):
            q = by_sow.get((s.sow - FRAME_S * k) % 604800)
            if q is None:
                break
            pages[int(q.fields["pnum"])] = q.fields
        if len(pages) < PAGES:
            continue
        f = {}
        for k in range(1, PAGES + 1):
            f.update(pages[k])
        e = {k: f[k] for k in ("delta_n", "m0", "cus", "sqrt_a", "cis", "crc", "crs",
                               "omega0", "idot", "af0", "af2")}
        for name in SPLIT:
            e[name] = _join(f, name)
        e.update(toe=float(f["toe"]), toc=float(f["toc"]), tgd=f["tgd1"], tgd1=f["tgd1"],
                 tgd2=f["tgd2"], iode=int(f["aode"]), iodc=int(f["aodc"]),
                 urai=int(f["urai"]), health=int(f["sat_h1"]), wn_bdt=int(f["wn"]),
                 week=int(f["wn"]) + BDT_WEEK_OFFSET, mu=MU_BDS, system="b1i", prn=ch.prn,
                 geo=True, nav="D2 (beta)")
        ch.ephemeris = e
        ch.week = int(f["wn"])
        ch.iono = {k: f[k] for k in ("alpha0", "alpha1", "alpha2", "alpha3",
                                     "beta0", "beta1", "beta2", "beta3")}
        break
    if ch.week is None:
        w = next((s.fields["wn"] for s in sf1 if s.fields.get("pnum") == 1), None)
        ch.week = None if w is None else int(w)
    for s in ch.subframes:
        if s.fra_id == 5 and s.fields.get("pnum") == 102:
            ch.utc = {k: s.fields[k] for k in ("dt_ls", "dt_lsf", "wn_lsf", "a0_utc", "a1_utc",
                                               "dn")}
    ch.hea = health_words(ch.subframes, (35, 36, 116),
                          lambda s: 37 <= s.fields["pnum"] <= 60 or 95 <= s.fields["pnum"] <= 100)
    corr = D2Corrections()
    corr.add(ch.subframes, ch.prn)
    n_dt, n_igp = corr.counts()
    extra = (f"; corrections for {n_dt} satellites, {n_igp} grid points"
             if n_dt or n_igp else "")
    if not sf1:
        ch.note = f"D2 (beta): no subframe-1 page found in {ch.bits} bits" + extra
    elif ch.ephemeris is None:
        have = sorted({int(s.fields["pnum"]) for s in sf1})
        ch.note = f"D2 (beta): pages {have} of subframe 1 – a complete set takes 30 s" + extra
    else:
        ch.note = "D2 (beta): ephemeris complete" + extra


def decode_track(tr) -> D1Channel:
    bs = bits_from_track(tr)
    ch = D1Channel(prn=tr.prn, bits=len(bs.soft))
    if len(bs.soft) >= SUBFRAME_BITS + 11:
        soft = np.where(bs.valid, bs.soft, 0.0)
        ch.subframes = find_subframes(soft, bs.period, bs.sample)
    assemble(ch)
    return ch


# --------------------------------------------------------------------------- corrections
class D2Corrections:
    """Integrity, differential corrections and ionospheric grid from the D2
    messages of one or more GEOs (beta). Times are GPS seconds of week
    (BDT SOW + 14 s) of the frame start. `add` may see the same subframes
    again (live: the stored window is decoded repeatedly)."""

    def __init__(self):
        # prn → {t: (Δt [m] or None, RURAI, UDREI or None)}
        self.sat: Dict[int, Dict[float, Tuple[Optional[float], int, Optional[int]]]] = {}
        self.grid: Dict[int, Tuple[float, int, float]] = {}     # IGP → (dτ [m], GIVEI, t)
        self.geos: set = set()
        self.frames = 0

    # ---- input
    def add(self, subframes: Sequence[D1Subframe], geo: int) -> None:
        frames: Dict[int, Dict[int, dict]] = {}
        for s in subframes:
            frames.setdefault(s.sow, {})[s.fra_id] = s.fields
        for sow, fr in frames.items():
            t = (sow + BDT_GPS_S) % 604800.0
            f5 = fr.get(5)
            sath2 = int(fr[2]["sath2"]) if 2 in fr else None
            if f5 is not None and sath2 is not None and not sath2 & 1:
                for k, igp in enumerate(ion_page_igps(int(f5["pnum"]))):
                    old = self.grid.get(igp)
                    if old is None or old[2] <= t:
                        self.grid[igp] = (f5["dtau%d" % k], int(f5["givei%d" % k]), t)
            if 2 not in fr or sath2 & 2:               # MSB: RURA, UDRE, Δt bad
                continue
            self.geos.add(geo)
            self.frames += 1
            self._frame(fr, t)

    def _frame(self, fr: Dict[int, dict], t: float) -> None:
        f2 = fr[2]
        ids = [k for k in range(1, 31) if f2["bdid%d" % k]]
        f4 = fr.get(4)
        if f4 is not None and int(f4["bdepid"]) == 3:
            ids += [k for k in range(31, 64) if f4["bdid%d" % k]]
        page = int(f2["pnum2"])
        if not 1 <= page <= 6:
            return
        udrei = {}
        for k, prn in enumerate(ids[:24], 1):
            src = f2 if k <= 18 else f4
            if src is not None and (k <= 18 or int(src["bdepid"]) == 3):
                udrei[prn] = int(src["udrei%d" % k])
        slots = [(3 * (page - 1) + 1, f2, "a")]
        if 3 in fr:
            slots += [(3 * (page - 1) + 2, fr[3], "b"), (3 * (page - 1) + 3, fr[3], "c")]
        if f4 is not None and int(f4["bdepid"]) == 3:
            slots.append((18 + page, f4, "d"))
        for k, src, x in slots:
            if k > len(ids):
                continue
            prn = ids[k - 1]
            raw = int(round(src["dt_" + x] / _DT))
            dt = None if raw == DT_NONE else float(src["dt_" + x])
            self.sat.setdefault(prn, {})[t] = (dt, int(src["rurai_" + x]), udrei.get(prn))
        # UDREI of the other satellites (updated every 3 s)
        for prn, u in udrei.items():
            h = self.sat.get(prn)
            if h:
                last = max(h)
                if last < t:
                    dt, ru, _ = h[last]
                    h[t] = (dt, ru, u)

    # ---- output
    def counts(self) -> Tuple[int, int]:
        return (sum(1 for h in self.sat.values() if any(v[0] is not None for v in h.values())),
                len(self.grid))

    def for_sat(self, prn: int, t: float) -> Optional[dict]:
        """Newest Δt of a B1I satellite (PRN) received up to t, within 60 s:
        {"dt_m", "rura_m", "udre_m"}; None without a usable value."""
        h = self.sat.get(prn)
        if not h:
            return None
        ts = [x for x in h if 0.0 <= _age(t, x) <= DT_TIMEOUT_S and h[x][0] is not None]
        if not ts:
            return None
        x = min(ts, key=lambda v: _age(t, v))
        dt, ru, ud = h[x]
        udre = UDRE_M[ud] if ud is not None else math.inf
        if math.isinf(udre) or ru == 15:
            return None
        return {"dt_m": dt, "rura_m": RURA_M[ru], "udre_m": udre, "age_s": _age(t, x)}

    def iono(self, lat: float, lon: float, az: float, el: float, t: float
             ) -> Optional[Tuple[float, float]]:
        """Slant delay on B1I [m] and σ² [m²] at the pierce point (375 km) by the
        weighted bilinear interpolation of ICD 5.3.3.9.3 (at least three valid
        surrounding grid points); None outside the grid or without data."""
        plat, plon, fpp = pierce_point_375(lat, lon, az, el)
        if not (7.5 <= plat <= 55.0 and 70.0 <= plon <= 145.0):
            return None
        la1 = min(7.5 + math.floor((plat - 7.5) / 2.5) * 2.5, 52.5)
        lo1 = min(70.0 + math.floor((plon - 70.0) / 5.0) * 5.0, 140.0)
        xp, yp = (plon - lo1) / 5.0, (plat - la1) / 2.5
        corners = ((la1, lo1, (1 - xp) * (1 - yp)), (la1, lo1 + 5, xp * (1 - yp)),
                   (la1 + 2.5, lo1 + 5, xp * yp), (la1 + 2.5, lo1, (1 - xp) * yp))
        num = var = wsum = 0.0
        used = 0
        for la, lo, w in corners:
            g = self.grid.get(IGP_AT.get((la, lo), 0))
            if g is None or g[0] >= 63.75 or abs(_age(t, g[2])) > GRID_TIMEOUT_S:
                continue                               # not monitored / not available / old
            num += w * g[0]
            var += w * (GIVE_M[g[1]] / K999) ** 2
            wsum += w
            used += 1
        if used < 3 or wsum <= 0:
            return None
        return fpp * num / wsum, fpp * fpp * var / wsum

    def state(self, t: Optional[float] = None) -> dict:
        """For the display (live tab): GEOs, per satellite the newest Δt/UDRE/RURA
        (with whether it is usable at t) and the valid grid points."""
        if t is None:
            times = [x for h in self.sat.values() for x in h] + [g[2] for g in self.grid.values()]
            t = max(times) if times else 0.0
        sats = []
        for prn in sorted(self.sat):
            h = self.sat[prn]
            last = max(h, key=lambda x: -_age(t, x) if _age(t, x) >= 0 else -1e9)
            dt, ru, ud = h[last]
            sats.append({"prn": prn, "dt_m": dt, "rurai": ru, "udrei": ud,
                         "rura_m": RURA_M[ru], "udre_m": None if ud is None else UDRE_M[ud],
                         "age_s": _age(t, last), "usable": self.for_sat(prn, t) is not None})
        grid = [(*igp_position(i), d, g) for i, (d, g, _) in sorted(self.grid.items())
                if d < 63.75]
        return {"geos": sorted(self.geos), "frames": self.frames, "sats": sats, "grid": grid,
                "grid_points": len(self.grid), "summary": self.summary()}

    def summary(self) -> str:
        n_dt, n_igp = self.counts()
        return (f"BeiDou D2 (beta) from {', '.join(f'C{g:02d}' for g in sorted(self.geos)) or '–'}"
                f": Δt for {n_dt} satellites, ionosphere grid {n_igp} of 320 points")


def _age(t: float, t_i: float) -> float:
    d = (t - t_i) % 604800.0
    return d - 604800.0 if d > 302400.0 else d


def pierce_point_375(lat: float, lon: float, az: float, el: float
                     ) -> Tuple[float, float, float]:
    """Pierce point (lat, lon [°]) at 375 km and the obliquity factor."""
    re_ = 6378137.0
    e, a = math.radians(el), math.radians(az)
    phi, lam = math.radians(lat), math.radians(lon)
    rr = re_ / (re_ + H_IONO_M) * math.cos(e)
    psi = math.pi / 2 - e - math.asin(rr)
    phi_p = math.asin(math.sin(phi) * math.cos(psi) + math.cos(phi) * math.sin(psi) * math.cos(a))
    lam_p = lam + math.asin(max(-1.0, min(1.0, math.sin(psi) * math.sin(a) / math.cos(phi_p))))
    return math.degrees(phi_p), (math.degrees(lam_p) + 180.0) % 360.0 - 180.0, \
        1.0 / math.sqrt(1.0 - rr * rr)


def corrections_from(channels) -> Optional[D2Corrections]:
    """D2 corrections of all decoded GEO channels (None if there are none)."""
    c = D2Corrections()
    for ch in channels:
        if getattr(ch, "system", "") in ("b1i", "b3i", "b2i") and b1i.is_geo(ch.prn):
            c.add(ch.subframes, ch.prn)
    return c if any(c.counts()) else None


# --------------------------------------------------------------------------- encoder (tests)
def page_info(eph: dict, sow: int, iono: Optional[dict] = None) -> List[int]:
    """Information bits of the subframe-1 page of the frame that starts at sow."""
    from .d1nav import EXAMPLE_IONO
    pnum = sow // FRAME_S % PAGES + 1
    v = dict(eph, **(iono or EXAMPLE_IONO), pre=0b11100010010, fra_id=1, sow=sow, pnum=pnum)
    for name in SPLIT:
        v.update(_split(eph[name], name))
    return write_fields(v, page_table(pnum))


def correction_infos(sow: int, corr: Optional[dict]) -> List[List[int]]:
    """Information bits of subframes 2–5 of the frame at sow. corr (all optional):
    {"dt": {prn: Δt [m]}, "rurai": {prn: i}, "udrei": {prn: i},
    "grid": {igp: (dτ [m], GIVEI)}, "hea": {prn: health word}}; the satellites with Δt get BDID = 1."""
    corr = corr or {}
    head = {"pre": 0b11100010010, "sow": sow}
    page = sow // FRAME_S % 6 + 1                  # 18 s cycle of subframes 2–4
    ids = sorted(corr.get("dt", {}))
    def slot(k):
        if k > len(ids):
            return 0, DT_NONE * _DT
        p = ids[k - 1]
        return corr.get("rurai", {}).get(p, 2), corr["dt"][p]
    v2 = dict(head, fra_id=2, pnum2=page, sath2=0)
    v2.update({"bdid%d" % p: 1 for p in ids if p <= 30})
    v4 = dict(head, fra_id=4, bdepid=3 if any(p > 30 for p in ids) else 0)
    v4.update({"bdid%d" % p: 1 for p in ids if p > 30})
    for k, p in enumerate(ids[:24], 1):
        (v2 if k <= 18 else v4)["udrei%d" % k] = corr.get("udrei", {}).get(p, 3)
    v2["rurai_a"], v2["dt_a"] = slot(3 * (page - 1) + 1)
    v3 = dict(head, fra_id=3)
    v3["rurai_b"], v3["dt_b"] = slot(3 * (page - 1) + 2)
    v3["rurai_c"], v3["dt_c"] = slot(3 * (page - 1) + 3)
    v4["rurai_d"], v4["dt_d"] = slot(18 + page)
    p5 = sow // FRAME_S % 120 + 1
    v5 = dict(head, fra_id=5, pnum=p5)
    grid = corr.get("grid", {})
    for k, igp in enumerate(ion_page_igps(p5)):
        d, g = grid.get(igp, (63.875, 15))
        v5["dtau%d" % k], v5["givei%d" % k] = d, g
    if p5 in (35, 36, 116):
        v5.update({"hea%d" % p: v for p, v in corr.get("hea", {}).items()})
    return [write_fields(v2, SF2), write_fields(v3, SF3), write_fields(v4, SF4),
            write_fields(v5, sf5_table(p5))]


def encode_bits(eph: dict, sow_start: int, n_bits: int, iono: Optional[dict] = None,
                corr: Optional[dict] = None) -> np.ndarray:
    """D2 bits (0/1) from the frame start sow_start (a multiple of 3 s)."""
    out, sow = [], int(sow_start)
    while sum(map(len, out)) < n_bits:
        out.append(encode_subframe(page_info(eph, sow, iono)))
        for info in correction_infos(sow, corr):
            out.append(encode_subframe(info))
        sow = (sow + FRAME_S) % 604800
    return np.concatenate(out)[:n_bits]


# nominal longitudes of the BeiDou GEO slots [°E] (synthetic signals only)
GEO_LON = {1: 140.0, 2: 80.0, 3: 110.5, 4: 160.0, 5: 58.75,
           59: 144.5, 60: 140.0, 61: 80.0, 62: 110.5, 63: 160.0}


def example_ephemeris(prn: int, toe: float, wn_bdt: int, lon_deg: Optional[float] = None
                      ) -> dict:
    """Plausible GEO ephemeris (about geostationary at lon_deg, default: the
    PRN's slot) for synthetic signals."""
    if lon_deg is None:
        lon_deg = GEO_LON.get(prn, 140.0)
    from .d1nav import OMEGA_E_BDS
    # ICD GEO frame: the orbit is given in a frame tilted by +5° about x, so an
    # equatorial orbit has i0 = −5° there and its node on the x axis
    # (Ω0 = ωe·toe); the longitude is the argument of latitude (M0, ω = 0).
    e = {"delta_n": 0.0, "cuc": 1e-6, "m0": float(np.radians((lon_deg + 180.0) % 360.0 - 180.0)),
         "e": 0.0004, "cus": 2e-6, "crc": 100.0, "crs": -50.0, "sqrt_a": 6493.4, "toe": toe,
         "i0": -0.0873, "cic": 1e-8, "omega_dot": 0.0, "cis": -1e-8, "idot": 0.0, "omega": 0.0,
         "toc": toe, "af0": 1e-4, "af1": 1e-12, "af2": 0.0, "tgd1": 2e-9, "tgd2": -1e-9,
         "aode": 1, "aodc": 1, "urai": 0, "sat_h1": 0, "wn": wn_bdt}
    e["omega0"] = float((OMEGA_E_BDS * toe + np.pi) % (2 * np.pi) - np.pi)
    return e
