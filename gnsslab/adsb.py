"""Stage 11: aircraft as GNSS observers – online ADS-B data for the guard.

Every aircraft with ADS-B broadcasts how good its own GNSS position is:

  * NIC   Navigation Integrity Category: radius of containment (NIC 7: within
          0.2 NM = 370 m, NIC 8: 185 m, NIC 0: unknown)
  * NACp  Navigation Accuracy Category for Position (NACp 8: 95 % within
          93 m, NACp 9: 30 m, NACp 0: unknown)
  * SIL   Source Integrity Level

Under jamming the aircraft's receiver loses its fix: NIC and NACp fall to
low values or 0. Aircraft at 10 km height see a jammer on the ground from
several hundred kilometres. So the share of aircraft with degraded values
in a region is an early warning of regional jamming, independent of the
own receiver (the idea behind public maps such as gpsjam.org).

Spoofing looks different: NIC/NACp may stay good while the positions
become implausible – an aircraft far from where it last had good GNSS
(readsb marks lost GNSS with gpsOkBefore/gpsOkLat/gpsOkLon), several
aircraft at one point at different heights, positions that jump between
two queries faster than the aircraft flies.

Data: community networks of ADS-B receivers with the readsb/ADSBexchange
v2 format. Both are queried without a key, only for a circle of up to
250 NM:

  * adsb.lol  – https://api.adsb.lol, data under ODbL 1.0, 500 queries a
                day per address without a key
  * adsb.fi   – https://opendata.adsb.fi, personal non-commercial use
                only, 1 query per second, cite adsb.fi with a link

The query contains the centre of the circle. It is rounded (default 0.5°,
about 55 km) so that it does not give away the exact location; nothing
else is sent. Only aircraft data is received – nothing is transmitted by
radio.

Limits: aircraft have better antennas and filters than a HackRF behind a
window and react to other jammers; small local jammers are not seen by
them; traffic is thin at night; one aircraft with degraded values may just
have an equipment fault. Only the share over many aircraft says something.
"""

from __future__ import annotations

import json
import math
import time
import urllib.error
import urllib.request
from dataclasses import dataclass, field
from typing import Dict, List, Optional, Sequence, Tuple

SOURCES = {
    "adsb.lol": {"url": "https://api.adsb.lol/v2/point/{lat}/{lon}/{radius}",
                 "home": "https://adsb.lol",
                 "credit": "aircraft data © adsb.lol contributors, ODbL 1.0"},
    "adsb.fi": {"url": "https://opendata.adsb.fi/api/v3/lat/{lat}/lon/{lon}/dist/{radius}",
                "home": "https://adsb.fi",
                "credit": "aircraft data from adsb.fi (https://adsb.fi), "
                          "personal non-commercial use"},
}
DEFAULT_SOURCE = "adsb.lol"
DEFAULT_RADIUS_NM = 150          # 278 km
MAX_RADIUS_NM = 250
DEFAULT_INTERVAL_S = 300.0       # 288 queries a day (adsb.lol: 500 without a key)
MIN_INTERVAL_S = 60.0
ROUND_DEG = 0.5                  # centre of the query rounded to this

NIC_OK = 7                       # NIC below: containment radius > 0.2 NM
NACP_OK = 8                      # NACp below: 95 % error > 93 m
MAX_AGE_S = 60.0                 # positions older than this are not used
NM = 1852.0
KT = NM / 3600.0
FT = 0.3048

# readsb message types whose position comes from the aircraft's own GNSS
ADSB_TYPES = ("adsb_icao", "adsb_icao_nt", "adsr_icao", "adsb_other", "adsr_other")


def round_centre(lat: float, lon: float, step: float = ROUND_DEG) -> Tuple[float, float]:
    """Centre of the query rounded to `step` degrees (privacy)."""
    if step <= 0:
        return round(lat, 4), round(lon, 4)
    r = lambda v: round(round(v / step) * step, 4)      # noqa: E731
    return r(lat), ((r(lon) + 180.0) % 360.0) - 180.0


def query_url(lat: float, lon: float, radius_nm: float = DEFAULT_RADIUS_NM,
              source: str = DEFAULT_SOURCE, step: float = ROUND_DEG) -> str:
    """URL of the query; the centre is rounded with round_centre."""
    if source not in SOURCES:
        raise ValueError(f"unknown source {source!r} (known: {', '.join(SOURCES)})")
    la, lo = round_centre(lat, lon, step)
    radius = int(max(1, min(MAX_RADIUS_NM, round(radius_nm))))
    return SOURCES[source]["url"].format(lat=f"{la:g}", lon=f"{lo:g}", radius=radius)


class FetchError(RuntimeError):
    """Query failed; retry_after: seconds the service asks to wait (HTTP 429)."""

    def __init__(self, text: str, retry_after: Optional[float] = None):
        super().__init__(text)
        self.retry_after = retry_after


def fetch(lat: float, lon: float, radius_nm: float = DEFAULT_RADIUS_NM,
          source: str = DEFAULT_SOURCE, timeout: float = 20.0, step: float = ROUND_DEG) -> dict:
    """One query: the JSON answer of the service (dict with 'ac', 'now', …)."""
    from . import __version__
    url = query_url(lat, lon, radius_nm, source, step)
    req = urllib.request.Request(url, headers={"User-Agent": f"GNSS-Lab/{__version__}",
                                               "Accept": "application/json"})
    try:
        with urllib.request.urlopen(req, timeout=timeout) as r:
            data = json.loads(r.read().decode("utf-8"))
    except urllib.error.HTTPError as e:
        wait = e.headers.get("Retry-After") if e.headers else None
        try:
            wait = float(wait) if wait is not None else None
        except ValueError:
            wait = None
        raise FetchError(f"{source}: HTTP {e.code}", wait) from None
    except (urllib.error.URLError, OSError, ValueError) as e:
        raise FetchError(f"{source}: {getattr(e, 'reason', e)}") from None
    if not isinstance(data, dict) or not isinstance(data.get("ac", data.get("aircraft")), list):
        raise FetchError(f"{source}: unexpected answer")
    return data


# ---------------------------------------------------------------------------
# Aircraft records
# ---------------------------------------------------------------------------
@dataclass
class Aircraft:
    hex: str
    lat: float
    lon: float
    kind: str = ""
    flight: str = ""
    alt_ft: Optional[float] = None       # geometric, else barometric altitude
    gs_kt: Optional[float] = None
    nic: Optional[int] = None
    nac_p: Optional[int] = None
    sil: Optional[int] = None
    version: Optional[int] = None
    seen_pos: float = 0.0
    gps_ok_before: Optional[float] = None   # time [s] until which GNSS was fine
    gps_ok_lat: Optional[float] = None
    gps_ok_lon: Optional[float] = None
    t: float = 0.0                       # time of the position [s since 1970]

    @property
    def adsb(self) -> bool:
        """Position from the aircraft's own GNSS (not MLAT, not TIS-B)."""
        return self.kind in ADSB_TYPES and self.version != 0

    @property
    def degraded(self) -> bool:
        """GNSS of the aircraft lost or degraded."""
        if self.gps_ok_before is not None:
            return True
        return (self.nic is not None and self.nic < NIC_OK) or \
            (self.nac_p is not None and self.nac_p < NACP_OK)

    @property
    def quality(self) -> str:
        return "lost" if self.gps_ok_before is not None else \
            "degraded" if self.degraded else "good"


def _num(v) -> Optional[float]:
    try:
        f = float(v)
    except (TypeError, ValueError):
        return None
    return f if math.isfinite(f) else None


def parse(data: dict) -> Tuple[float, List[Aircraft]]:
    """(time of the answer [s since 1970], aircraft with a recent position)."""
    now = _num(data.get("now")) or time.time() * 1000.0
    now = now / 1000.0 if now > 1e11 else now          # adsb.lol/adsb.fi: milliseconds
    out = []
    for a in data.get("ac", data.get("aircraft")) or []:
        if not isinstance(a, dict):
            continue
        lat, lon = _num(a.get("lat")), _num(a.get("lon"))
        if lat is None or lon is None:
            continue
        seen = _num(a.get("seen_pos")) or 0.0
        if seen > MAX_AGE_S:
            continue
        alt = _num(a.get("alt_geom"))
        if alt is None:
            alt = _num(a.get("alt_baro"))               # "ground" → None
        ok = _num(a.get("gpsOkBefore"))
        if ok is not None and ok > 1e11:
            ok /= 1000.0
        intv = lambda k: None if _num(a.get(k)) is None else int(_num(a.get(k)))  # noqa: E731
        out.append(Aircraft(
            hex=str(a.get("hex", "")).lower(), lat=lat, lon=lon, kind=str(a.get("type", "")),
            flight=str(a.get("flight", "")).strip(), alt_ft=alt, gs_kt=_num(a.get("gs")),
            nic=intv("nic"), nac_p=intv("nac_p"), sil=intv("sil"), version=intv("version"),
            seen_pos=seen, gps_ok_before=ok, gps_ok_lat=_num(a.get("gpsOkLat")),
            gps_ok_lon=_num(a.get("gpsOkLon")), t=now - seen))
    return now, out


def distance_m(lat1: float, lon1: float, lat2: float, lon2: float) -> float:
    """Great-circle distance (sphere, R = 6371 km)."""
    p1, p2 = math.radians(lat1), math.radians(lat2)
    dp, dl = p2 - p1, math.radians(lon2 - lon1)
    h = math.sin(dp / 2) ** 2 + math.cos(p1) * math.cos(p2) * math.sin(dl / 2) ** 2
    return 2 * 6_371_000.0 * math.asin(min(1.0, math.sqrt(h)))


def east_north_km(lat: float, lon: float, lat0: float, lon0: float) -> Tuple[float, float]:
    """Local east/north [km] of a point relative to a centre (equirectangular)."""
    return (math.radians(lon - lon0) * 6371.0 * math.cos(math.radians(lat0)),
            math.radians(lat - lat0) * 6371.0)


# ---------------------------------------------------------------------------
# Assessment
# ---------------------------------------------------------------------------
@dataclass
class AdsbParams:
    min_aircraft: int = 5            # fewer ADS-B aircraft: no statement
    share_suspicious: float = 0.10   # share of degraded aircraft
    share_alarm: float = 0.30
    min_degraded: Tuple[int, int] = (2, 3)       # and at least this many (suspicious, alarm)
    cluster_m: float = 2000.0        # aircraft closer than this …
    cluster_dalt_ft: float = 3000.0  # … but with heights this different: one spoofed point
    jump_factor: float = 1.5         # implied speed > factor·ground speed + margin
    jump_margin_kt: float = 150.0
    spoof_far_m: float = 20_000.0    # good again but far from the last good position


@dataclass
class Assessment:
    t: float                          # time of the data [s since 1970]
    source: str
    radius_nm: float
    n_aircraft: int = 0               # all with a position
    n_adsb: int = 0                   # with their own GNSS position
    degraded: List[Aircraft] = field(default_factory=list)
    lost: List[Aircraft] = field(default_factory=list)
    spoofed: List[Tuple[Aircraft, str]] = field(default_factory=list)
    jam_level: int = 0
    spoof_level: int = 0
    jam_text: str = ""
    spoof_text: str = ""
    aircraft: List[Aircraft] = field(default_factory=list)

    @property
    def share(self) -> Optional[float]:
        return len(self.degraded) / self.n_adsb if self.n_adsb else None

    def summary(self) -> str:
        if not self.n_adsb:
            return f"no ADS-B aircraft within {self.radius_nm:.0f} NM"
        return (f"{self.n_adsb} aircraft within {self.radius_nm:.0f} NM: "
                f"{len(self.degraded)} with degraded GNSS ({100 * self.share:.0f} %), "
                f"{len(self.lost)} lost it, {len(self.spoofed)} with implausible positions")

    def as_dict(self, lat0: Optional[float] = None, lon0: Optional[float] = None) -> dict:
        """For the user interface; positions as east/north [km] from the centre."""
        pts = []
        if lat0 is not None and lon0 is not None:
            flagged = {a.hex for a, _ in self.spoofed}
            for a in self.aircraft:
                if not a.adsb:
                    continue
                e, n = east_north_km(a.lat, a.lon, lat0, lon0)
                pts.append({"e": e, "n": n, "q": "spoofed" if a.hex in flagged else a.quality,
                            "alt_ft": a.alt_ft})
        return {"t": self.t, "source": self.source, "credit": SOURCES.get(self.source, {}).get("credit", self.source),
                "radius_nm": self.radius_nm, "n_adsb": self.n_adsb,
                "n_degraded": len(self.degraded), "n_lost": len(self.lost),
                "n_spoofed": len(self.spoofed), "share": self.share,
                "jam_level": self.jam_level, "spoof_level": self.spoof_level,
                "jam_text": self.jam_text, "spoof_text": self.spoof_text,
                "summary": self.summary(), "points": pts,
                "spoofed": [f"{a.flight or a.hex}: {why}" for a, why in self.spoofed]}


class Watch:
    """Assesses successive queries of one region; keeps the last position of each
    aircraft to recognise jumps."""

    def __init__(self, par: Optional[AdsbParams] = None, source: str = DEFAULT_SOURCE,
                 radius_nm: float = DEFAULT_RADIUS_NM):
        self.par = par or AdsbParams()
        self.source = source
        self.radius_nm = radius_nm
        self._last: Dict[str, Aircraft] = {}
        self.last: Optional[Assessment] = None

    def assess(self, data: dict) -> Assessment:
        p = self.par
        now, acs = parse(data)
        z = Assessment(t=now, source=self.source, radius_nm=self.radius_nm,
                       n_aircraft=len(acs), aircraft=acs)
        own = [a for a in acs if a.adsb]
        z.n_adsb = len(own)
        z.degraded = [a for a in own if a.degraded]
        z.lost = [a for a in own if a.gps_ok_before is not None]
        z.spoofed = self._spoofing(own)
        for a in own:
            self._last[a.hex] = a
        # forget aircraft not seen for an hour
        self._last = {k: a for k, a in self._last.items() if now - a.t < 3600.0}
        n, k = z.n_adsb, len(z.degraded)
        if n < p.min_aircraft:
            z.jam_text = (f"only {n} ADS-B aircraft within {self.radius_nm:.0f} NM – "
                          "too few for a statement")
        else:
            share = k / n
            z.jam_level = 2 if share >= p.share_alarm and k >= p.min_degraded[1] else \
                1 if share >= p.share_suspicious and k >= p.min_degraded[0] else 0
            z.jam_text = (f"{k} of {n} aircraft within {self.radius_nm:.0f} NM report degraded "
                          f"GNSS ({100 * share:.0f} %)" + (f", {len(z.lost)} lost it"
                                                           if z.lost else ""))
        s = len(z.spoofed)
        z.spoof_level = 2 if s >= 3 else 1 if s >= 1 else 0
        z.spoof_text = ("no implausible aircraft positions" if not s else
                        f"{s} aircraft with implausible positions: "
                        + "; ".join(f"{a.flight or a.hex} {why}" for a, why in z.spoofed[:3]))
        self.last = z
        return z

    def _spoofing(self, own: Sequence[Aircraft]) -> List[Tuple[Aircraft, str]]:
        p = self.par
        out: Dict[str, Tuple[Aircraft, str]] = {}
        for a in own:
            # good values again, but far from the last position with good GNSS
            if a.gps_ok_before is not None and a.gps_ok_lat is not None and \
                    a.gps_ok_lon is not None and not ((a.nic is not None and a.nic < NIC_OK) or
                                                      (a.nac_p is not None and a.nac_p < NACP_OK)):
                d = distance_m(a.lat, a.lon, a.gps_ok_lat, a.gps_ok_lon)
                dt = max(a.t - a.gps_ok_before, 0.0)
                reach = (a.gs_kt or 500.0) * KT * dt * p.jump_factor + p.spoof_far_m
                if d > reach:
                    out[a.hex] = (a, f"{d / 1000:.0f} km from its last good GNSS position "
                                     "with good integrity")
            # jump since the last query
            b = self._last.get(a.hex)
            if b is not None and a.t > b.t:
                d = distance_m(a.lat, a.lon, b.lat, b.lon)
                gs = max(a.gs_kt or 0.0, b.gs_kt or 0.0)
                vmax = (p.jump_factor * gs + p.jump_margin_kt) * KT
                if d > vmax * (a.t - b.t) + 5_000.0:
                    out.setdefault(a.hex, (a, f"jumped {d / 1000:.0f} km in "
                                              f"{a.t - b.t:.0f} s"))
        # several aircraft at one point but at different heights
        for i, a in enumerate(own):
            near = [b for b in own[i + 1:]
                    if a.alt_ft is not None and b.alt_ft is not None
                    and abs(a.alt_ft - b.alt_ft) > p.cluster_dalt_ft
                    and distance_m(a.lat, a.lon, b.lat, b.lon) < p.cluster_m]
            if len(near) >= 2:
                for c in [a] + near:
                    out.setdefault(c.hex, (c, f"one of {len(near) + 1} aircraft at the same "
                                              "point at different heights"))
        return list(out.values())


def example_answer(now_s: float, lat0: float, lon0: float, n: int = 20, degraded: int = 0,
                   lost: int = 0, spoof_cluster: int = 0, seed: int = 1) -> dict:
    """Invented answer in the readsb format (tests, demonstration)."""
    import random
    rnd = random.Random(seed)
    ac = []
    for i in range(n):
        a = {"hex": f"{0x3c0000 + i:06x}", "type": "adsb_icao", "version": 2,
             "flight": f"TST{i:03d}", "lat": lat0 + rnd.uniform(-1.5, 1.5),
             "lon": lon0 + rnd.uniform(-2.0, 2.0), "alt_geom": rnd.choice([12000, 24000, 36000]),
             "gs": 420.0, "nic": 8, "nac_p": 10, "sil": 3, "seen_pos": rnd.uniform(0, 5)}
        if i < degraded:
            a.update(nic=0, nac_p=0)
        if i < lost:
            a.update(gpsOkBefore=(now_s - 300) * 1000.0, gpsOkLat=a["lat"], gpsOkLon=a["lon"])
        ac.append(a)
    for j in range(spoof_cluster):
        ac.append({"hex": f"{0x4c0000 + j:06x}", "type": "adsb_icao", "version": 2,
                   "flight": f"SPF{j:03d}", "lat": lat0 + 0.5, "lon": lon0 + 0.5,
                   "alt_geom": 10000 + 8000 * j, "gs": 430.0, "nic": 8, "nac_p": 9, "sil": 3,
                   "seen_pos": 1.0})
    return {"now": now_s * 1000.0, "ac": ac, "msg": "No error", "total": len(ac)}
