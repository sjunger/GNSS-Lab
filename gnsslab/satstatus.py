"""Stage 12: satellite status – from the signal and from the operators.

Every navigation message says whether its satellite may be used: GPS
(health in subframe 1 and the almanac), Galileo (E1-B signal health and data
validity, almanac), BeiDou (SatH1, almanac). The receiver decodes these
anyway; this module collects them per satellite and writes them, with the
time of each change, to an info file (JSON, and a text table next to it).

The operators publish the status too, with the reason and the planned
outages:

  * GPS     – US Coast Guard Navigation Center (NAVCEN), GPS constellation
              status: the latest NANU (Notice Advisory to Navstar Users) of
              each satellite, https://www.navcen.uscg.gov/gps-constellation
  * Galileo – European GNSS Service Centre (GSC), constellation information:
              USABLE / NOT USABLE / … and the active NAGU of each satellite,
              https://www.gsc-europa.eu/system-service-status/constellation-information
  * BeiDou  – the test and assessment centre of the CSNO publishes no
              machine-readable status (and its certificate had expired when
              this was written): status from the signal only.

The pages are fetched opt-in and at most once an hour, nothing about the
receiver is sent with them (a plain request with the program name), and a
copy is kept in the data folder.

Both sources check each other. A satellite that the signal calls healthy
while its operator lists it as not usable is a spoofing hint: a simple
spoofer generates every satellite as healthy. The reverse (signal: out of
service, operator: usable) is a note – the page can lag behind.
"""

from __future__ import annotations

import datetime as dt
import html
import json
import os
import re
import time
import urllib.error
import urllib.request
from typing import Callable, Dict, List, Optional, Tuple

from . import d1nav, position as po

USABLE = "usable"
NOT_USABLE = "not usable"
TESTING = "testing"
COMMISSIONING = "commissioning"
PLANNED = "outage planned"
UNKNOWN = "unknown"

SOURCES = {
    "gps": {"name": "NAVCEN", "url": "https://www.navcen.uscg.gov/gps-constellation",
            "credit": "GPS status: US Coast Guard Navigation Center (NAVCEN)"},
    "galileo": {"name": "GSC",
                "url": "https://www.gsc-europa.eu/system-service-status/constellation-information",
                "credit": "Galileo status: European GNSS Service Centre (GSC)"},
}
MIN_INTERVAL_S = 3600.0               # the pages change a few times a month


class FetchError(Exception):
    pass


# ---------------------------------------------------------------------------
# names
# ---------------------------------------------------------------------------
def sat_name(sid: int) -> Optional[str]:
    """Satellite of a receiver id, independent of the signal: 'G05' for G05 and
    G05 L5, 'E14' for E14 and E14 E5a, 'C27' for C27, C27i and C27 B2a; None
    for SBAS and GLONASS."""
    name = po.sat_label(sid)
    m = re.match(r"([GEC])(\d\d)", name)
    return f"{m.group(1)}{m.group(2)}" if m else None


def signal_name(sid: int) -> Optional[str]:
    """Key of the status list: the satellite ('G05'), but the signals of the L5, E5b
    and L2 bands by their own name ('G05 L5', 'E14 E5a'): they carry a health flag of
    their own – every GPS satellite is healthy on L1 and flags L5 as unhealthy."""
    return None if sat_name(sid) is None else \
        po.sat_label(sid) if po.system_of(sid) in BAND_SIGNALS else sat_name(sid)


BAND_SIGNALS = ("l5", "e5a", "b2a", "e5b", "b2b", "l2c", "b3i", "b2i")


def system_of(name: str) -> str:
    return {"G": "gps", "E": "galileo", "C": "beidou"}[name[0]]


# ---------------------------------------------------------------------------
# operator pages
# ---------------------------------------------------------------------------
def _cells(row: str) -> List[str]:
    return [html.unescape(re.sub(r"<[^>]+>", " ", c)).replace("\xa0", " ").split()
            for c in re.findall(r"<td[^>]*>(.*?)</td>", row, re.S)]


def _text(words: List[str]) -> str:
    return " ".join(words)


_JDAY = re.compile(r"JDAY\s+(\d{3})/(\d{4})\s*-\s*JDAY\s+(\d{3})/(\d{4})")
_LASTING = ("UNUSUFN", "UNUNOREF", "DECOM")            # until further notice / for good
_FORECAST = ("FCSTDV", "FCSTMX", "FCSTEXTD", "FCSTUUFN")


def _jday(year: int, doy: str, hhmm: str) -> float:
    t = dt.datetime(year, 1, 1, tzinfo=dt.timezone.utc) + dt.timedelta(
        days=int(doy) - 1, hours=int(hhmm[:2]), minutes=int(hhmm[2:]))
    return t.timestamp()


def parse_navcen(page: str, now: Optional[float] = None) -> Dict[str, dict]:
    """GPS constellation table of NAVCEN: {'G05': {status, type, subject, start,
    end}}. The table holds the latest NANU of each satellite; its type and
    time window (JDAY in the subject) give the status at `now` (unix time)."""
    now = time.time() if now is None else now
    i = page.find("view-field-gps-prn-table-column")
    if i < 0:
        raise FetchError("NAVCEN: no constellation table in the page")
    body = page[i:]
    body = body[:body.find("</table>")]
    out: Dict[str, dict] = {}
    for row in re.findall(r"<tr[^>]*>(.*?)</tr>", body, re.S):
        cells = {h: _text(html.unescape(re.sub(r"<[^>]+>", " ", c)).replace("\xa0", " ")
                          .split())
                 for h, c in re.findall(r'<td headers="view-field-([a-z-]+)-table-column"'
                                        r'[^>]*>(.*?)</td>', row, re.S)}
        prn = cells.get("gps-prn", "")
        if not prn.isdigit():
            continue
        typ = cells.get("nanu-type", "").upper()
        subj = cells.get("nanu-subject", "")
        rec = {"status": USABLE, "type": typ or None, "subject": subj or None,
               "start": None, "end": None,
               "block": cells.get("gps-con-block-type") or None}
        year = None
        m = re.search(r"(\d{4})\s*$", cells.get("nanu-outage-start-date", ""))
        if m:
            year = int(m.group(1))
        w = _JDAY.search(subj)
        if w and year:
            a = _jday(year, w.group(1), w.group(2))
            b = _jday(year + (int(w.group(3)) < int(w.group(1))), w.group(3), w.group(4))
            rec["start"], rec["end"] = a, b
        if typ in _LASTING:
            rec["status"] = NOT_USABLE
        elif rec["start"] is not None and rec["start"] <= now <= rec["end"] \
                and typ not in ("FCSTCANC",):
            rec["status"] = NOT_USABLE
        elif typ in _FORECAST and rec["start"] is not None and now < rec["start"]:
            rec["status"] = PLANNED
        elif typ == "UNUSABLE" and rec["end"] is None:
            rec["status"] = NOT_USABLE
        out[f"G{int(prn):02d}"] = rec
    if not out:
        raise FetchError("NAVCEN: constellation table without satellites")
    return out


_GSC_STATUS = {"USABLE": USABLE, "NOT USABLE": NOT_USABLE, "NOT AVAILABLE": NOT_USABLE,
               "TESTING": TESTING, "UNDER COMMISSIONING": COMMISSIONING}


def parse_gsc(page: str) -> Dict[str, dict]:
    """Galileo constellation table of the GSC: {'E14': {status, type, subject,
    nagu, name}}."""
    i = page.find("Constellation Status")
    if i < 0:
        raise FetchError("GSC: no constellation table in the page")
    body = page[i:]
    body = body[:body.find("</table>")]
    out: Dict[str, dict] = {}
    for row in re.findall(r"<tr[^>]*>(.*?)</tr>", body, re.S):
        c = [_text(x) for x in _cells(row)]
        if len(c) < 4 or not re.fullmatch(r"E\d\d", c[1]):
            continue
        word = c[3].upper()
        out[c[1]] = {"status": _GSC_STATUS.get(word, UNKNOWN), "type": (c[5] if len(c) > 5
                                                                        else "") or None,
                     "subject": (c[6] if len(c) > 6 else "") or None,
                     "nagu": (c[4] if len(c) > 4 else "") or None, "name": c[0],
                     "operator_text": word}
    if not out:
        raise FetchError("GSC: constellation table without satellites")
    return out


PARSERS = {"gps": lambda page, now: parse_navcen(page, now),
           "galileo": lambda page, now: parse_gsc(page)}


def fetch_page(url: str, timeout: float = 30.0) -> str:
    from . import __version__
    req = urllib.request.Request(url, headers={"User-Agent": f"GNSS-Lab/{__version__}",
                                               "Accept": "text/html"})
    try:
        with urllib.request.urlopen(req, timeout=timeout) as r:
            return r.read(2_000_000).decode("utf-8", "replace")
    except urllib.error.HTTPError as e:
        raise FetchError(f"HTTP {e.code}") from None
    except (urllib.error.URLError, OSError, ValueError) as e:
        raise FetchError(str(getattr(e, "reason", e))) from None


def default_dir() -> str:
    from .appdir import data_dir
    return os.path.join(data_dir(), "satstatus")


def gps_blocks(cache: Optional[str] = None) -> Dict[int, str]:
    """{PRN: "IIR-M"} from the page of NAVCEN kept by the last query, whatever its age: the
    block changes only when a satellite is replaced. No query here; {} without a page."""
    try:
        with open(os.path.join(cache or default_dir(), "gps.html"), encoding="utf-8") as fh:
            recs = parse_navcen(fh.read())
    except (OSError, ValueError, FetchError):
        return {}
    return {int(k[1:]): r["block"] for k, r in recs.items() if r["block"]}


def operator_status(systems=("gps", "galileo"), cache: Optional[str] = None,
                    max_age_s: float = MIN_INTERVAL_S, now: Optional[float] = None,
                    fetch: Optional[Callable[[str], str]] = None) -> Tuple[dict, List[str]]:
    """Status of the operators: ({'G05': {..., 'system', 'source'}}, notes).
    A page younger than max_age_s is taken from the data folder; a failed
    query falls back to the cached copy (its age is noted)."""
    now = time.time() if now is None else now
    cache = cache or default_dir()
    fetch = fetch or fetch_page
    out: dict = {}
    notes: List[str] = []
    for sysname in systems:
        src = SOURCES.get(sysname)
        if src is None:
            notes.append(f"{sysname}: no machine-readable status of the operator – "
                         f"status from the signal only")
            continue
        path = os.path.join(cache, f"{sysname}.html")
        page, age = None, None
        if os.path.exists(path):
            age = now - os.path.getmtime(path)
        if age is not None and age < max_age_s:
            with open(path, encoding="utf-8") as fh:
                page = fh.read()
        else:
            try:
                page = fetch(src["url"])
                os.makedirs(cache, exist_ok=True)
                with open(path, "w", encoding="utf-8") as fh:
                    fh.write(page)
                age = 0.0
            except FetchError as e:
                if age is None:
                    notes.append(f"{src['name']} ({sysname}): query failed ({e})")
                    continue
                notes.append(f"{src['name']} ({sysname}): query failed ({e}) – copy of "
                             f"{age / 3600:.0f} h ago")
                with open(path, encoding="utf-8") as fh:
                    page = fh.read()
        try:
            recs = PARSERS[sysname](page, now)
        except FetchError as e:
            notes.append(str(e))
            continue
        for k, r in recs.items():
            out[k] = dict(r, system=sysname, source=src["name"], age_s=age)
    return out, notes


# ---------------------------------------------------------------------------
# status from the signal
# ---------------------------------------------------------------------------
def health_text(system: str, eph: dict) -> str:
    """Readable health of a navigation message (ephemeris or almanac)."""
    h = eph.get("health", 0)
    if system == "galileo" and "e1b_hs" in eph:
        hs = {0: "", 1: "out of service", 2: "will be out of service", 3: "in test"}
        parts = [hs.get(eph["e1b_hs"], "")] if eph.get("e1b_hs") else []
        if eph.get("e1b_dvs"):
            parts.append("data without guarantee")
        return ", ".join(p for p in parts if p) or "healthy"
    return "healthy" if not h else f"unhealthy (health {h})"


class SignalStatus:
    """Per satellite: what its own signal (ephemeris, else almanac of any
    satellite) says, with the time of the last change."""

    def __init__(self):
        self.sats: Dict[str, dict] = {}
        self.changes: List[dict] = []

    def update(self, t_unix: float, sid: int, system: str, eph: dict, source: str) -> Optional[str]:
        """Takes one message; returns a text when the status changed."""
        name = signal_name(sid)
        if name is None:
            return None
        healthy = eph.get("health", 0) == 0
        text = health_text(system, eph)
        old = self.sats.get(name)
        if old is not None and old["source"] == "ephemeris" and source == "almanac":
            return None                                  # the own ephemeris wins
        rec = {"system": system_of(name), "healthy": healthy, "text": text,
               "source": source, "since": t_unix if old is None or old["healthy"] != healthy
               or old["text"] != text else old["since"], "seen": t_unix}
        self.sats[name] = rec
        if old is not None and (old["healthy"] != healthy or old["text"] != text):
            msg = f"{name}: signal now {text} (was {old['text']}, {source})"
            self.changes.append({"t": t_unix, "sat": name, "text": msg})
            return msg
        return None


# ---------------------------------------------------------------------------
# comparison and info file
# ---------------------------------------------------------------------------
def compare(signal: Dict[str, dict], operator: Dict[str, dict],
            used: Optional[set] = None) -> List[dict]:
    """Disagreements: [{'sat', 'level' (1 spoofing hint, 0 note), 'text'}]."""
    out = []
    for name, s in sorted(signal.items()):
        sat = name.split()[0]                            # 'E14 E5a' → 'E14'
        o = operator.get(sat)
        if o is None or o["status"] == UNKNOWN:
            continue
        if s["healthy"] and o["status"] in (NOT_USABLE, TESTING, COMMISSIONING):
            why = o.get("subject") or o.get("operator_text") or o["status"]
            out.append({"sat": name, "level": 1 if s["source"] == "ephemeris" else 0,
                        "text": f"{name}: signal says healthy, {o['source']} says "
                                f"{o['status']} ({why})"
                                + (" – used for the position" if used and sat in used
                                   else "")})
        elif not s["healthy"] and o["status"] == USABLE and not name.endswith(" L5"):
            # (GPS L5 is not operational yet; the page speaks of the satellite)
            out.append({"sat": name, "level": 0,
                        "text": f"{name}: signal says {s['text']}, {o['source']} says usable "
                                f"(the page may lag)"})
    return out


def info(signal: Dict[str, dict], operator: Dict[str, dict], findings: List[dict],
         notes: List[str], t_unix: float, bds_hea: Optional[Dict[int, int]] = None) -> dict:
    """bds_hea: health words of the BeiDou almanac (d1nav.health_words), signal by signal."""
    sats = {}
    for name in sorted(set(signal) | set(operator), key=lambda n: (n[0], n)):
        s, o = signal.get(name), operator.get(name.split()[0])
        sats[name] = {"system": system_of(name),
                      "signal": None if s is None else {
                          "healthy": s["healthy"], "text": s["text"], "source": s["source"],
                          "since": _iso(s["since"])},
                      "operator": None if o is None else {
                          k: o.get(k) for k in ("status", "type", "subject", "nagu", "source")
                          if o.get(k) is not None} | (
                          {"outage": [_iso(o["start"]), _iso(o["end"])]}
                          if o.get("start") else {})}
    return {"time": _iso(t_unix), "satellites": sats,
            "beidou_almanac_health": {f"C{sv:02d}": {"word": v, "text": d1nav.hea_text(v)}
                                      for sv, v in sorted((bds_hea or {}).items())},
            "disagreements": [f["text"] for f in findings], "notes": notes,
            "credits": [s["credit"] for s in SOURCES.values()]}


def _iso(t: Optional[float]) -> Optional[str]:
    if t is None:
        return None
    return dt.datetime.fromtimestamp(t, dt.timezone.utc).strftime("%Y-%m-%d %H:%M:%S UTC")


def text_table(d: dict) -> str:
    """The info as a readable table."""
    lines = [f"GNSS-Lab satellite status, {d['time']}", "",
             f"{'Sat':<7} {'Signal':<34} {'Operator':<16} Reason"]
    for name, r in d["satellites"].items():
        s, o = r["signal"], r["operator"] or {}
        sig = "–" if s is None else f"{s['text']} ({s['source']})"
        reason = o.get("subject") or ""
        if o.get("outage"):
            reason = f"{reason} [{o['outage'][0]} – {o['outage'][1]}]".strip()
        lines.append(f"{name:<7} {sig:<34} {o.get('status', '–'):<16} {reason}")
    if d.get("beidou_almanac_health"):
        lines += ["", "BeiDou health by signal (from the almanac, for B1I, B2I and B3I):"]
        groups: Dict[str, List[str]] = {}
        for name, r in d["beidou_almanac_health"].items():
            groups.setdefault(r["text"], []).append(name)
        lines += [f"  {t}: {' '.join(s)}" for t, s in groups.items()]
    if d["disagreements"]:
        lines += ["", "Disagreements:"] + [f"  {x}" for x in d["disagreements"]]
    if d["notes"]:
        lines += ["", "Notes:"] + [f"  {x}" for x in d["notes"]]
    lines += ["", "Sources: " + "; ".join(d["credits"])]
    return "\n".join(lines) + "\n"


def write_info(path: str, d: dict) -> None:
    """Writes the info as JSON and, next to it, as a text table (.txt)."""
    os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
    tmp = path + ".tmp"
    with open(tmp, "w", encoding="utf-8") as fh:
        json.dump(d, fh, indent=1, ensure_ascii=False)
    os.replace(tmp, path)
    base = path[:-5] if path.endswith(".json") else path
    with open(base + ".txt", "w", encoding="utf-8") as fh:
        fh.write(text_table(d))
