"""Almanacs of GPS, Galileo, BeiDou and GLONASS and the visibility prediction for the search.

An almanac is a coarse orbit (Kepler elements without perturbations) that
every satellite broadcasts for all satellites of its system. It stays good to
a few kilometres for days, enough to tell which satellites are above the
horizon – so the live search can skip the others (stage 7).

Common form of one almanac (dict):
    system, prn, week (GPS week count), toa (s of the system's week),
    sqrt_a, e, i0 (absolute, rad), omega0, omega_dot, omega, m0 (rad, rad/s),
    af0, af1, health, source
Sources: IS-GPS-200 table 20-VI (subframes 4/5), Galileo OS SIS ICD word
types 7–10, BDS-SIS-ICD-B1C-1.0 tables 7-13 to 7-17 (B-CNAV1 pages 2 and 4).
GLONASS almanacs have their own form (node passage, ΔT, ε, ω – see
gnav.almanac_from) and are stored by orbital slot (position.GLO_SLOT_ID + n).
"""

from __future__ import annotations

import math
from typing import Callable, Dict, Iterable, List, Optional

import numpy as np

WEEK_S = 604800.0
MU = {"gps": 3.986005e14, "galileo": 3.986004418e14, "beidou": 3.986004418e14}
OMEGA_E = {"gps": 7.2921151467e-5, "galileo": 7.2921151467e-5, "beidou": 7.2921150e-5}
# system time − GPS time [s] (BDT has no 14 leap seconds of GPS since 2006)
TIME_OFFSET = {"gps": 0.0, "galileo": 0.0, "beidou": -14.0, "glonass": 0.0}  # GLONASS: toa
                                                       # already in GPS time (node passage)
GAL_SQRT_A_REF = math.sqrt(29_600_000.0)          # Galileo: √A = √A_ref + Δ√A
GAL_I_REF = math.radians(56.0)
GPS_I_REF = 0.30 * math.pi


def t_ref(alm: dict) -> float:
    """Reference time of the almanac as GPS seconds since the GPS epoch."""
    return alm["week"] * WEEK_S + alm["toa"] - TIME_OFFSET[alm["system"]]


def resolve_week(alm: dict, t_now: float) -> dict:
    """Fill in the week of an almanac whose week is missing or truncated
    (GPS 8 bits, Galileo 2 bits): the reference time nearest to t_now
    [GPS s since the epoch]."""
    if alm.get("week") is not None and not alm.get("week_bits"):
        return alm
    toa = alm["toa"] - TIME_OFFSET[alm["system"]]
    w = round((t_now - toa) / WEEK_S)
    bits = alm.get("week_bits")
    if bits and alm.get("week") is not None:           # keep the transmitted low bits
        m = 1 << bits
        w += ((alm["week"] - w) % m + m // 2) % m - m // 2
    out = dict(alm, week=int(w))
    out.pop("week_bits", None)
    return out


def position(alm: dict, t_gps: float) -> np.ndarray:
    """ECEF position [m] at GPS time t_gps (s since the GPS epoch)."""
    sysname = alm["system"]
    if sysname == "glonass":                      # node elements, not Kepler (stage 9)
        from .gnav import almanac_position
        return almanac_position(alm, t_gps)
    dt = t_gps - t_ref(alm)
    a = alm["sqrt_a"] ** 2
    n = math.sqrt(MU[sysname] / a ** 3)
    m = alm["m0"] + n * dt
    e = alm["e"]
    ek = m
    for _ in range(10):
        ek -= (ek - e * math.sin(ek) - m) / (1 - e * math.cos(ek))
    v = math.atan2(math.sqrt(1 - e * e) * math.sin(ek), math.cos(ek) - e)
    u = v + alm["omega"]
    r = a * (1 - e * math.cos(ek))
    we = OMEGA_E[sysname]
    om = alm["omega0"] + (alm["omega_dot"] - we) * dt - we * alm["toa"]
    x, y = r * math.cos(u), r * math.sin(u)
    ci = math.cos(alm["i0"])
    return np.array([x * math.cos(om) - y * ci * math.sin(om),
                     x * math.sin(om) + y * ci * math.cos(om),
                     y * math.sin(alm["i0"])])


# ---------------------------------------------------------------------------
# decoding helpers
# ---------------------------------------------------------------------------
def from_gps(sv: int, f: dict) -> Optional[dict]:
    """GPS almanac page (subframe 5 pages 1–24, subframe 4 pages 2–5, 7–10):
    fields read with navigation.FIELDS_ALMANAC. The week follows from the
    time of reception (8-bit WNa only on page 25)."""
    if not 1 <= sv <= 32 or f.get("sqrt_a", 0) < 1000:
        return None                                   # dummy page
    return {"system": "gps", "prn": sv, "source": "lnav", "week": None, "toa": f["toa"],
            "sqrt_a": f["sqrt_a"], "e": f["e"], "i0": GPS_I_REF + f["delta_i"],
            "omega0": f["omega0"], "omega_dot": f["omega_dot"], "omega": f["omega"],
            "m0": f["m0"], "af0": f["af0"], "af1": f["af1"], "health": f["health"]}


def _galileo(svid: int, head: tuple, el: dict, sfx: str, m0: float, af0: float, af1: float,
             hs: int) -> dict:
    return {"system": "galileo", "prn": svid, "source": "inav", "week": head[1],
            "week_bits": 2, "toa": head[2], "sqrt_a": GAL_SQRT_A_REF + el["dsqrt_a" + sfx],
            "e": el["e" + sfx], "i0": GAL_I_REF + el["delta_i" + sfx],
            "omega0": el["omega0" + sfx], "omega_dot": el["omega_dot" + sfx],
            "omega": el["omega" + sfx], "m0": m0, "af0": af0, "af1": af1, "health": hs}


def from_galileo(words: List[tuple]) -> List[dict]:
    """Galileo almanacs from I/NAV word types 7–10 in transmission order,
    words = [(word type, fields)] (fields of inav.WORDS). A set of three
    satellites (same IODa) is split over the four words: 7+8 give the first,
    8+9 the second, 9+10 the third satellite."""
    out = []
    last: Dict[int, dict] = {}
    for wt, f in words:
        if wt not in (7, 8, 9, 10):
            continue
        if any(g["ioda"] != f["ioda"] for g in last.values()):
            last = {}                                # a new almanac set
        last[wt] = f
        head = next(((g["ioda"], g["wna"], g["toa"]) for k, g in sorted(last.items())
                     if k in (7, 9)), None)
        if head is None:
            continue
        if wt == 8 and 7 in last:
            w7 = last[7]
            out.append(_galileo(w7["svid1"], head, w7, "", w7["m0"], f["af0"], f["af1"],
                                f["e1b_hs"]))
        elif wt == 9 and 8 in last:
            w8 = last[8]
            out.append(_galileo(w8["svid2"], head, w8, "_2", f["m0_2"], f["af0_2"], f["af1_2"],
                                f["e1b_hs_2"]))
        elif wt == 10 and 9 in last:
            el = dict(last[9], omega0_3=f["omega0_3"], omega_dot_3=f["omega_dot_3"])
            out.append(_galileo(el["svid3"], head, el, "_3", f["m0_3"], f["af0_3"], f["af1_3"],
                                f["e1b_hs_3"]))
    return [a for a in out if 1 <= a["prn"] <= 36]


# ---------------------------------------------------------------------------
# store and visibility
# ---------------------------------------------------------------------------
class AlmanacStore:
    """Almanacs by satellite id (see position.sat_id), the newest kept."""

    def __init__(self, items: Optional[Dict[int, dict]] = None):
        self.items: Dict[int, dict] = dict(items or {})

    def add(self, sid: int, alm: dict, t_now: float) -> bool:
        """Store an almanac; True if it is new or newer than the stored one."""
        alm = resolve_week(alm, t_now)
        old = self.items.get(sid)
        if old is not None and t_ref(old) >= t_ref(alm):
            return False
        self.items[sid] = alm
        return True

    def __len__(self) -> int:
        return len(self.items)

    def systems(self) -> Dict[str, int]:
        out: Dict[str, int] = {}
        for a in self.items.values():
            out[a["system"]] = out.get(a["system"], 0) + 1
        return out

    def elevations(self, t_gps: float, ecef: np.ndarray, sids: Iterable[int],
                   max_age_s: float = 14 * 86400.0,
                   fallback: Optional[Callable[[int], Optional[np.ndarray]]] = None
                   ) -> Dict[int, float]:
        """Elevation [°] of each satellite at GPS time t_gps (s since the epoch)
        seen from ecef. Satellites without an almanac (or older than max_age_s)
        use fallback(sid) → position, or are left out."""
        from .position import azimuth_elevation
        out = {}
        for sid in sids:
            alm = self.items.get(sid)
            pos = None
            if alm is not None and abs(t_gps - t_ref(alm)) <= max_age_s:
                pos = position(alm, t_gps)
            elif fallback is not None:
                pos = fallback(sid)
            if pos is not None:
                out[sid] = float(azimuth_elevation(ecef, pos)[1])
        return out
