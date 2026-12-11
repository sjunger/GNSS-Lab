"""Stage 8: space weather as context for the measurements.

GNSS-Lab does not compute a correction from space weather: the broadcast
ionosphere models (Klobuchar, BDGIM, NeQuick-G) have no input for it, and the
planetary Kp index says *that* the ionosphere is disturbed, not by how many
TECU above the receiver. Space weather is used for three things instead:

* context: the conditions at the time of a recording or a live session are
  shown and stored with the result (Kp, solar wind, X-ray flux, F10.7);
* weighting: during a geomagnetic storm the Kalman filter trusts the
  ionosphere model less (larger measurement noise at low elevation);
* the guard: satellite losses and position jumps during a storm or a solar
  flare are not taken for jamming or spoofing without saying so.

Data come from files – nothing is fetched while measuring. `gnsslab
spaceweather fetch` loads the current values of the NOAA Space Weather
Prediction Center (SWPC) into the cache folder; files from elsewhere (the GFZ
Potsdam Kp file, older SWPC downloads) can be read too. The readers accept
the SWPC JSON products as tables (a header row followed by rows) and as lists
of objects, and the GFZ text format "Kp_ap_since_1932.txt".

NOAA scales (https://www.swpc.noaa.gov/noaa-scales-explanation):
G1–G5 geomagnetic storm for Kp 5–9 (5- … 5+ count as 5), R1–R5 radio blackout for X-ray flares
M1, M5, X1, X10, X20 (GOES 0.1–0.8 nm flux 1e-5 … 2e-3 W/m²).
"""

from __future__ import annotations

import bisect
import datetime as dt
import glob
import json
import math
import os
import sys
from dataclasses import dataclass, field
from typing import Dict, Iterable, List, Optional, Sequence, Tuple

UTC = dt.timezone.utc

# Products of the NOAA SWPC that `fetch` loads (path below SWPC_BASE, cache name)
SWPC_BASE = "https://services.swpc.noaa.gov/"
SWPC_PRODUCTS = (
    ("products/noaa-planetary-k-index.json", "kp_3h.json"),
    ("json/planetary_k_index_1m.json", "kp_1m.json"),
    ("json/rtsw/rtsw_wind_1m.json", "wind_1m.json"),
    ("json/rtsw/rtsw_mag_1m.json", "mag_1m.json"),
    ("json/goes/primary/xrays-7-day.json", "xray_7d.json"),
    ("json/f107_cm_flux.json", "f107.json"),
)

# how long a value stays valid around its time stamp [s]
VALID_S = {"kp": 3 * 3600, "speed": 1800, "density": 1800, "bz": 1800, "bt": 1800,
           "xray": 600, "f107": 2 * 86400}

# Kp → 1σ of the residual error of the broadcast ionosphere model in the zenith
# on L1 [m]. A heuristic: in quiet conditions the models leave about half of
# the delay (≈ 0.5–1 m over Central Europe); in a storm the TEC can grow by tens
# of TECU within hours, which no broadcast model follows (1 TECU = 0.16 m).
IONO_SIGMA_BY_KP = ((0.0, 0.5), (4.0, 1.0), (5.0, 2.0), (6.0, 3.0), (7.0, 5.0), (8.0, 8.0))

XRAY_CLASSES = (("X", 1e-4), ("M", 1e-5), ("C", 1e-6), ("B", 1e-7), ("A", 1e-8))
R_SCALE = ((2e-3, 5), (1e-3, 4), (1e-4, 3), (5e-5, 2), (1e-5, 1))


def cache_dir() -> str:
    """Folder of the space weather files (next to the ephemeris cache)."""
    if sys.platform == "darwin":
        base = os.path.expanduser("~/Library/Caches/GNSS-Lab")
    elif sys.platform.startswith("win"):
        base = os.path.join(os.environ.get("LOCALAPPDATA", os.path.expanduser("~")), "GNSS-Lab")
    else:
        base = os.path.join(os.environ.get("XDG_CACHE_HOME", os.path.expanduser("~/.cache")),
                            "gnsslab")
    return os.path.join(base, "spaceweather")


# ---------------------------------------------------------------------------
# Scales
# ---------------------------------------------------------------------------
def g_scale(kp: Optional[float]) -> int:
    """NOAA geomagnetic storm scale: 0 (none) … 5 for Kp 5 … 9."""
    if kp is None:
        return 0
    return max(0, min(5, kp_class(kp) - 4))


def kp_class(kp: float) -> int:
    """Integer Kp class: 5-, 5o and 5+ (4.67 … 5.33) are all Kp 5."""
    return int(math.floor(kp + 1 / 3 + 1e-6))


def r_scale(flux: Optional[float]) -> int:
    """NOAA radio blackout scale from the GOES 0.1–0.8 nm flux [W/m²]."""
    if flux is None:
        return 0
    for limit, r in R_SCALE:
        if flux >= limit:
            return r
    return 0


def xray_class(flux: Optional[float]) -> str:
    """Flare class like 'M2.3' (A … X)."""
    if flux is None or flux <= 0:
        return "–"
    for letter, base in XRAY_CLASSES:
        if flux >= base:
            return f"{letter}{flux / base:.1f}"
    return f"A{flux / 1e-8:.1f}"


def kp_text(kp: Optional[float]) -> str:
    """Kp in the usual notation: 4.67 → '5-', 5.0 → '5o', 5.33 → '5+'."""
    if kp is None:
        return "–"
    third = int(round(kp * 3))
    whole, rest = divmod(third, 3)
    if rest == 0:
        return f"{whole}o"
    if rest == 1:
        return f"{whole}+"
    return f"{whole + 1}-"


def iono_sigma_m(kp: Optional[float]) -> float:
    """1σ ionosphere model error in the zenith on L1 [m] for Kp (heuristic)."""
    if kp is None:
        return 0.0
    out = IONO_SIGMA_BY_KP[0][1]
    for k, s in IONO_SIGMA_BY_KP:
        if kp_class(kp) >= k:
            out = s
    return out


def slant_factor(el_deg: float) -> float:
    """Ionospheric mapping function (thin shell at 350 km)."""
    r = 6371.0 / (6371.0 + 350.0)
    c = math.cos(math.radians(max(el_deg, 0.0)))
    return 1.0 / math.sqrt(1.0 - (r * c) ** 2)


# ---------------------------------------------------------------------------
# Time series
# ---------------------------------------------------------------------------
def parse_time(text) -> Optional[dt.datetime]:
    """SWPC/GFZ time stamps ('2026-12-11 17:21:00.000', '2026-12-11T17:21:00Z', …)."""
    if text is None:
        return None
    if isinstance(text, dt.datetime):
        return text if text.tzinfo else text.replace(tzinfo=UTC)
    s = str(text).strip().replace("T", " ").rstrip("Z")
    for fmt in ("%Y-%m-%d %H:%M:%S.%f", "%Y-%m-%d %H:%M:%S", "%Y-%m-%d %H:%M", "%Y-%m-%d"):
        try:
            return dt.datetime.strptime(s, fmt).replace(tzinfo=UTC)
        except ValueError:
            pass
    return None


def _number(v) -> Optional[float]:
    try:
        x = float(v)
    except (TypeError, ValueError):
        return None
    if not math.isfinite(x) or x <= -9999 or x >= 99999:       # fill values (-99999, 1e5, …)
        return None
    return x


@dataclass
class Series:
    """Values of one quantity over time (sorted)."""
    name: str
    times: List[float] = field(default_factory=list)      # Unix seconds
    values: List[float] = field(default_factory=list)
    source: str = ""

    def add(self, t: dt.datetime, v: float) -> None:
        self.times.append(t.timestamp())
        self.values.append(v)

    def finish(self) -> "Series":
        if self.times:
            pairs = sorted(dict(zip(self.times, self.values)).items())
            self.times = [a for a, _ in pairs]
            self.values = [b for _, b in pairs]
        return self

    def at(self, when: dt.datetime, valid_s: float, mode: str = "last") -> Optional[float]:
        """Value valid at `when`: the latest one before it ("last") or the maximum
        within ±valid_s ("max", for flares and storms)."""
        if not self.times:
            return None
        t = when.timestamp()
        if mode == "max":
            i = bisect.bisect_left(self.times, t - valid_s)
            j = bisect.bisect_right(self.times, t + valid_s)
            return max(self.values[i:j]) if j > i else None
        i = bisect.bisect_right(self.times, t) - 1
        if i < 0 or t - self.times[i] > valid_s:
            return None
        return self.values[i]

    @property
    def span(self) -> Tuple[Optional[dt.datetime], Optional[dt.datetime]]:
        if not self.times:
            return None, None
        return (dt.datetime.fromtimestamp(self.times[0], UTC),
                dt.datetime.fromtimestamp(self.times[-1], UTC))


def _rows(data) -> List[dict]:
    """SWPC JSON as a list of dicts: tables (header row + rows) or lists of objects."""
    if isinstance(data, dict):
        data = [data]
    if not isinstance(data, list) or not data:
        return []
    if isinstance(data[0], list):
        head = [str(h).strip().lower() for h in data[0]]
        return [dict(zip(head, r)) for r in data[1:] if isinstance(r, list)]
    return [{str(k).strip().lower(): v for k, v in r.items()} for r in data if isinstance(r, dict)]


# keys of the SWPC products (lower case) → quantity
_KEYS = (
    ("kp", ("estimated_kp", "kp", "kp_index")),     # 1-min file: "kp" is text like "5M"
    ("speed", ("speed", "proton_speed")),
    ("density", ("density", "proton_density")),
    ("bz", ("bz_gsm", "bz")),
    ("bt", ("bt",)),
    ("f107", ("f10.7", "f107", "flux_f107")),
    ("xray", ("xray",)),                 # own archive files (see save_archive)
)


def read_json(path: str) -> Dict[str, Series]:
    """Reads one SWPC JSON product; returns the quantities it contains."""
    with open(path, encoding="utf-8") as fh:
        data = json.load(fh)
    rows = _rows(data)
    out: Dict[str, Series] = {}
    name = os.path.basename(path)
    for r in rows:
        t = parse_time(r.get("time_tag") or r.get("timestamp") or r.get("time"))
        if t is None:
            continue
        # real-time solar wind: several spacecraft per minute, "active" marks the one in use
        if r.get("active") is False:
            continue
        # GOES X-rays: only the long band 0.1–0.8 nm decides the flare class
        if "flux" in r and "energy" in r:
            if str(r.get("energy", "")).replace(" ", "") in ("0.1-0.8nm", "0.1-0.8"):
                v = _number(r.get("observed_flux") if r.get("flux") is None else r.get("flux"))
                if v is not None and v > 0:
                    out.setdefault("xray", Series("xray", source=name)).add(t, v)
            continue
        # F10.7 from the solar radio flux list (2800 MHz)
        if "flux" in r and ("frequency" in r or "f107" in name or "10cm" in name):
            if r.get("frequency") in (None, 2800, "2800"):
                v = _number(r.get("flux"))
                if v is not None and v > 0:
                    out.setdefault("f107", Series("f107", source=name)).add(t, v)
            continue
        for q, keys in _KEYS:
            for k in keys:
                if k in r:
                    v = _number(r[k])
                    if v is not None:
                        out.setdefault(q, Series(q, source=name)).add(t, v)
                        break
    return {k: s.finish() for k, s in out.items()}


def read_gfz_kp(path: str) -> Dict[str, Series]:
    """GFZ Potsdam 'Kp_ap_since_1932.txt' (or the 'nowcast' file of the same format):
    YYYY MM DD hh.h hh._m days days_m Kp ap D – the time is the start of the 3-h interval."""
    s = Series("kp", source=os.path.basename(path))
    with open(path, encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if not line.strip() or line.lstrip().startswith("#"):
                continue
            p = line.split()
            if len(p) < 8:
                continue
            try:
                t = dt.datetime(int(p[0]), int(p[1]), int(p[2]), tzinfo=UTC) + \
                    dt.timedelta(hours=float(p[3]))
            except ValueError:
                continue
            kp = _number(p[7])
            if kp is not None and kp >= 0:
                s.add(t, kp)
    return {"kp": s.finish()} if s.times else {}


def read(path: str) -> Dict[str, Series]:
    """Any supported file (JSON of the SWPC, text of the GFZ)."""
    if path.lower().endswith(".json"):
        return read_json(path)
    return read_gfz_kp(path)


# ---------------------------------------------------------------------------
# Conditions at one moment
# ---------------------------------------------------------------------------
@dataclass
class Conditions:
    """Space weather at one moment (None = not known)."""
    time: dt.datetime
    kp: Optional[float] = None
    kp_max_24h: Optional[float] = None
    speed: Optional[float] = None        # solar wind speed [km/s]
    density: Optional[float] = None      # proton density [1/cm³]
    bz: Optional[float] = None           # IMF Bz (GSM) [nT]; strongly negative drives storms
    xray: Optional[float] = None         # highest GOES 0.1–0.8 nm flux within ±10 min [W/m²]
    f107: Optional[float] = None         # solar radio flux 10.7 cm [sfu]
    sources: List[str] = field(default_factory=list)

    @property
    def known(self) -> bool:
        return any(v is not None for v in (self.kp, self.speed, self.bz, self.xray, self.f107))

    @property
    def g(self) -> int:
        return g_scale(self.kp)

    @property
    def r(self) -> int:
        return r_scale(self.xray)

    @property
    def storm(self) -> bool:
        """Geomagnetic storm (G1 or more)."""
        return self.g >= 1

    @property
    def flare(self) -> bool:
        """Radio blackout R2 or more (M5 flare): on the day side a solar radio burst can
        raise the noise at L-band."""
        return self.r >= 2

    @property
    def disturbed(self) -> bool:
        return self.storm or self.flare

    def iono_sigma_m(self) -> float:
        return iono_sigma_m(self.kp)

    def summary(self) -> str:
        if not self.known:
            return "no space weather data for this time"
        parts = []
        if self.kp is not None:
            g = f", G{self.g} storm" if self.g else ", quiet" if self.kp < 4 else ", unsettled"
            parts.append(f"Kp {kp_text(self.kp)}{g}")
        if self.speed is not None:
            parts.append(f"solar wind {self.speed:.0f} km/s"
                         + (f", Bz {self.bz:+.1f} nT" if self.bz is not None else ""))
        if self.xray is not None:
            parts.append(f"X-ray {xray_class(self.xray)}" + (f" (R{self.r})" if self.r else ""))
        if self.f107 is not None:
            parts.append(f"F10.7 {self.f107:.0f} sfu")
        return ", ".join(parts)

    def as_dict(self) -> dict:
        return {"time_utc": self.time.strftime("%Y-%m-%d %H:%M:%S"), "kp": self.kp,
                "kp_text": kp_text(self.kp), "kp_max_24h": self.kp_max_24h,
                "g_scale": self.g, "solar_wind_kms": self.speed, "density_cm3": self.density,
                "bz_nt": self.bz, "xray_wm2": self.xray, "xray_class": xray_class(self.xray),
                "r_scale": self.r, "f107_sfu": self.f107,
                "iono_sigma_zenith_m": self.iono_sigma_m() if self.kp is not None else None,
                "summary": self.summary(), "sources": self.sources}


class Archive:
    """All space weather files of a folder (or given files), merged per quantity."""

    def __init__(self, paths: Iterable[str] = ()):
        self.series: Dict[str, Series] = {}
        self.files: List[str] = []
        self.errors: List[str] = []
        for p in paths:
            self.add(p)

    @classmethod
    def from_dir(cls, folder: Optional[str] = None) -> "Archive":
        folder = folder or cache_dir()
        files = sorted(glob.glob(os.path.join(folder, "*.json")) +
                       glob.glob(os.path.join(folder, "*.txt")))
        return cls(files)

    def add(self, path: str) -> None:
        try:
            got = read(path)
        except (OSError, ValueError, UnicodeDecodeError) as e:
            self.errors.append(f"{os.path.basename(path)}: {e}")
            return
        if not got:
            self.errors.append(f"{os.path.basename(path)}: no known values")
            return
        self.files.append(path)
        for q, s in got.items():
            old = self.series.get(q)
            if old is None:
                self.series[q] = s
            else:          # merge: newer files win for the same time stamp
                merged = dict(zip(old.times, old.values))
                merged.update(zip(s.times, s.values))
                old.times, old.values = list(merged), list(merged.values())
                old.source = ", ".join(sorted(set(old.source.split(", ")) | {s.source}))
                old.finish()

    @property
    def empty(self) -> bool:
        return not self.series

    def at(self, when: dt.datetime) -> Conditions:
        when = parse_time(when) if not isinstance(when, dt.datetime) else \
            (when if when.tzinfo else when.replace(tzinfo=UTC))
        c = Conditions(when)
        s = self.series.get
        if s("kp"):
            c.kp = s("kp").at(when, VALID_S["kp"])
            c.kp_max_24h = s("kp").at(when - dt.timedelta(hours=12), 12 * 3600, "max")
        for q in ("speed", "density", "bz", "f107"):
            if s(q):
                setattr(c, q, s(q).at(when, VALID_S[q]))
        if s("xray"):
            c.xray = s("xray").at(when, VALID_S["xray"], "max")
        c.sources = sorted({sr.source for q, sr in self.series.items()
                            if getattr(c, q, None) is not None})
        return c

    def coverage(self) -> Dict[str, Tuple[Optional[dt.datetime], Optional[dt.datetime], int]]:
        return {q: (*s.span, len(s.times)) for q, s in sorted(self.series.items())}


    def save_archive(self, folder: str) -> List[str]:
        """Keeps the history: one table per quantity (archive_<q>.json, header row
        ["time_tag", q]). The SWPC files only cover the last days; the archive
        grows with every fetch, so older recordings can still be looked up."""
        out = []
        for q, sr in self.series.items():
            rows = [["time_tag", q]] + [
                [dt.datetime.fromtimestamp(t, UTC).strftime("%Y-%m-%d %H:%M:%S"), v]
                for t, v in zip(sr.times, sr.values)]
            path = os.path.join(folder, f"archive_{q}.json")
            tmp = path + ".part"
            with open(tmp, "w", encoding="utf-8") as fh:
                json.dump(rows, fh)
            os.replace(tmp, path)
            out.append(path)
        return out


def gps_to_utc(week: int, tow: float, leap_s: int = 18) -> dt.datetime:
    """GPS week and second of week → UTC."""
    return dt.datetime(1980, 1, 6, tzinfo=UTC) + dt.timedelta(weeks=week, seconds=tow - leap_s)


def conditions_at(when: dt.datetime, folder: Optional[str] = None,
                  files: Sequence[str] = ()) -> Optional[Conditions]:
    """Conditions from the cache folder (and extra files); None if there is no data."""
    a = Archive.from_dir(folder)
    for f in files:
        a.add(f)
    if a.empty:
        return None
    c = a.at(when)
    return c if c.known else None


# ---------------------------------------------------------------------------
# Download (only on request: `gnsslab spaceweather fetch`)
# ---------------------------------------------------------------------------
def fetch(folder: Optional[str] = None, base: str = SWPC_BASE, timeout: float = 20.0,
          output=print) -> List[str]:
    """Loads the SWPC products into the cache folder. Each file is checked to be JSON
    with known values before it replaces the old one. Returns the files written."""
    import urllib.request
    folder = folder or cache_dir()
    os.makedirs(folder, exist_ok=True)
    written = []
    for path, name in SWPC_PRODUCTS:
        url = base + path
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "GNSS-Lab"})
            with urllib.request.urlopen(req, timeout=timeout) as r:
                raw = r.read(20_000_000)
            data = json.loads(raw.decode("utf-8"))
        except Exception as e:                          # network, HTTP, JSON
            output(f"  {name}: not loaded ({e})")
            continue
        tmp = os.path.join(folder, name + ".part")
        with open(tmp, "w", encoding="utf-8") as fh:
            json.dump(data, fh)
        if not read_json(tmp):
            os.remove(tmp)
            output(f"  {name}: no known values – kept the old file")
            continue
        os.replace(tmp, os.path.join(folder, name))
        written.append(os.path.join(folder, name))
        output(f"  {name}: {len(raw) // 1024} kB")
    if written:
        Archive.from_dir(folder).save_archive(folder)
    return written
