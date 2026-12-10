"""Stored receiver clock drift: start value of the frequency offset for searches.

A satellite search estimates the receiver frequency offset as the median of the
Dopplers it finds. With 4–6 satellites this is often kHz off, because the
satellite Dopplers do not cancel out. The clock drift of a position fix gives
the offset to a few Hz (offset = −drift × f_L1), and the crystal of a HackRF
changes only by hundredths of a ppm within hours. Every position fix (GUI,
`gnsslab pos`, `gnsslab live`) therefore stores its drift here, and the next
search starts from it – checked against its detections (see
acquisition.check_plausibility, offset_prior).

The file lies next to the ephemeris cache; the environment variable
GNSSLAB_DRIFT_FILE replaces the path (tests).
"""

from __future__ import annotations

import json
import os
import time
from typing import Optional

from .constants import F_L1

ENV = "GNSSLAB_DRIFT_FILE"
MIN_CHANGE_PPM = 0.005          # smaller changes of the same origin are not written


def default_path() -> str:
    if os.environ.get(ENV):
        return os.environ[ENV]
    from .live import _cache_dir
    return os.path.join(_cache_dir("GNSS-Lab", "gnsslab"), "drift.json")


def is_synthetic(path: Optional[str]) -> bool:
    """Synthetic recordings (gnsslab synth) carry a FILE.json with their settings;
    their drift is simulated and says nothing about the receiver."""
    return bool(path) and os.path.isfile(os.path.expanduser(path) + ".json")


def load(path: Optional[str] = None) -> Optional[dict]:
    """{"drift_ppm", "time", "origin"} or None."""
    try:
        with open(path or default_path(), encoding="utf-8") as fh:
            d = json.load(fh)
        float(d["drift_ppm"])
        return d
    except (OSError, ValueError, KeyError, TypeError):
        return None


def store(ppm, origin: str, path: Optional[str] = None) -> bool:
    """Remember the clock drift [ppm] of a position fix. Returns True if written."""
    if ppm is None:
        return False
    try:
        ppm = float(ppm)
    except (TypeError, ValueError):
        return False
    if ppm != ppm or abs(ppm) > 100:                   # NaN or nonsense
        return False
    path = path or default_path()
    old = load(path)
    if old and old.get("origin") == origin and abs(float(old["drift_ppm"]) - ppm) < MIN_CHANGE_PPM:
        return False
    d = {"drift_ppm": ppm, "time": time.strftime("%Y-%m-%d %H:%M", time.localtime()),
         "origin": origin}
    try:
        os.makedirs(os.path.dirname(path) or ".", exist_ok=True)
        tmp = path + ".tmp"
        with open(tmp, "w", encoding="utf-8") as fh:
            json.dump(d, fh, indent=1)
        os.replace(tmp, path)
    except OSError:
        return False
    return True


def start_offset(path: Optional[str] = None) -> dict:
    """Start value of the frequency offset as keyword arguments for
    acquire/staged_search: offset_hz = −drift × f_L1, offset_prior = True."""
    d = load(path)
    if not d:
        return {}
    ppm = float(d["drift_ppm"])
    text = f"the clock drift {ppm:+.3f} ppm of the position fix of {d.get('time', '?')}"
    if d.get("origin"):
        text += f" ({d['origin']})"
    return {"offset_hz": -ppm * 1e-6 * F_L1, "offset_source": text, "offset_prior": True}
