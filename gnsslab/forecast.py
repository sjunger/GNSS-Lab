"""Sky forecast: which satellites stand where in the next hours, and when a position is best.

From the almanacs the receiver has kept from its live runs (EphemerisCache) – no internet. A
satellite counts if it is healthy, high enough and inside the part of the sky the antenna sees
(azimuth sector, e.g. a window to the west: 170–355°). The geometry is the PDOP of these
satellites, with one clock per constellation as in the position fix.

What the almanac cannot say: whether a signal gets through walls and trees, and which signals a
satellite sends. Older GPS satellites send no L5 or L2C, so for these bands the numbers are an
upper limit.
"""

from __future__ import annotations

import datetime as dt
from dataclasses import dataclass, field
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np

from . import almanac as alm_mod

MAX_AGE_S = 14 * 86400.0               # as for the search prediction
CONSTELLATIONS = ("gps", "galileo", "beidou", "glonass")
GPS_EPOCH = dt.datetime(1980, 1, 6, tzinfo=dt.timezone.utc)


def gps_time(when: dt.datetime, leap_s: int = 18) -> float:
    """GPS seconds since the epoch of a time with time zone."""
    return (when - GPS_EPOCH).total_seconds() + leap_s


def constellations(systems: Sequence[str]) -> Tuple[str, ...]:
    """The constellations behind signals such as "g2" or "l5"."""
    from .live import ORBIT_SYSTEM
    names = {ORBIT_SYSTEM.get(s, "beidou" if s == "b1i" else s) for s in systems}
    unknown = names - set(CONSTELLATIONS)
    if unknown:
        raise ValueError(f"unknown system {', '.join(sorted(unknown))}")
    return tuple(c for c in CONSTELLATIONS if c in names)


def name(sid: int, a: dict) -> str:
    """G05, E11, C30; GLONASS by frequency channel as in the receiver (R+03)."""
    if a["system"] == "glonass":
        return f"R{a['channel']:+03d}"
    return f"{ {'gps': 'G', 'galileo': 'E', 'beidou': 'C'}[a['system']]}{int(a['prn']):02d}"


def in_sector(az: float, sector: Optional[Tuple[float, float]]) -> bool:
    """Azimuth clockwise from the first to the second limit; (300, 60) goes over north."""
    if sector is None or abs(sector[1] - sector[0]) >= 360:
        return True
    a, b = sector
    return (az - a) % 360.0 <= (b - a) % 360.0


@dataclass
class Moment:
    time: dt.datetime                                 # UTC
    seen: Dict[str, Tuple[float, float]] = field(default_factory=dict)      # azimuth, elevation
    hidden: Dict[str, Tuple[float, float]] = field(default_factory=dict)    # up, but outside
    pdop: float = float("inf")


def pdop(views: Sequence[Tuple[str, float, float]]) -> float:
    """PDOP of (constellation, azimuth, elevation) with one clock per constellation."""
    kinds = sorted({v[0] for v in views})
    # a constellation with one satellite only spends it on its own clock
    if len(views) < 3 + len(kinds):
        return float("inf")
    az, el = (np.radians([v[i] for v in views]) for i in (1, 2))
    h = np.column_stack([np.cos(el) * np.sin(az), np.cos(el) * np.cos(az), np.sin(el)]
                        + [[float(v[0] == k) for v in views] for k in kinds])
    if np.linalg.matrix_rank(h) < h.shape[1]:
        return float("inf")
    return float(np.sqrt(np.trace(np.linalg.inv(h.T @ h)[:3, :3])))


def forecast(almanacs: Dict[int, dict], ecef: np.ndarray, start: dt.datetime, hours: float = 24.0,
             step_min: float = 10.0, systems: Sequence[str] = ("gps",), mask_deg: float = 10.0,
             sector: Optional[Tuple[float, float]] = None) -> List[Moment]:
    from .position import azimuth_elevation
    if hours <= 0 or step_min <= 0:
        raise ValueError("hours and step must be greater than 0")
    kinds = constellations(systems)
    out = []
    for i in range(int(hours * 60 / step_min + 1e-9) + 1):
        m = Moment(start + dt.timedelta(minutes=i * step_min))
        t, views = gps_time(m.time), {}
        for sid, a in almanacs.items():
            if a.get("system") not in kinds or a.get("health") or a.get("week") is None \
                    or abs(t - alm_mod.t_ref(a)) > MAX_AGE_S:
                continue
            az, el = azimuth_elevation(ecef, alm_mod.position(a, t))
            if el < mask_deg:
                continue
            az = float(az) % 360.0
            k, where = name(sid, a), m.seen if in_sector(az, sector) else m.hidden
            if k in where and where[k][1] >= el:
                continue                    # two GLONASS satellites on one channel: the higher one
            where[k] = (az, float(el))
            if where is m.seen:
                views[k] = (a["system"], az, float(el))
        m.pdop = pdop(list(views.values()))
        out.append(m)
    return out


def usable(almanacs: Dict[int, dict], when: dt.datetime, systems: Sequence[str]) -> int:
    """How many almanacs of these systems are fresh enough."""
    kinds, t = constellations(systems), gps_time(when)
    return sum(a.get("system") in kinds and a.get("week") is not None
               and abs(t - alm_mod.t_ref(a)) <= MAX_AGE_S for a in almanacs.values())


def windows(moments: Sequence[Moment], limit: float) -> List[Tuple[Moment, Moment, Moment]]:
    """(first, last, best) of each stretch with a PDOP up to limit."""
    out, run = [], []
    for m in list(moments) + [None]:
        if m is not None and m.pdop <= limit:
            run.append(m)
        elif run:
            out.append((run[0], run[-1], min(run, key=lambda x: x.pdop)))
            run = []
    return out


def span_text(w: Tuple[Moment, Moment, Moment], day: str = "%a ") -> str:
    """'Sun 05:53–06:13' in local time; the day again if it changes, one time if it is one step."""
    a, b = (m.time.astimezone() for m in w[:2])
    if a == b:
        return f"{a.strftime(day)}{a:%H:%M}"
    return f"{a.strftime(day)}{a:%H:%M}–{b.strftime(day) if a.date() != b.date() else ''}{b:%H:%M}"


def as_dict(m: Moment) -> dict:
    def sats(d):
        return {k: {"azimuth": round(a, 1), "elevation": round(e, 1)} for k, (a, e) in d.items()}
    return {"utc": m.time.isoformat(timespec="seconds"), "satellites": len(m.seen),
            "pdop": None if not np.isfinite(m.pdop) else round(m.pdop, 2),
            "seen": sats(m.seen), "outside_sector": sats(m.hidden)}
