"""Radar view: deviation of the position fixes from an exactly known receiver
position, as a diffuse cloud that fades with age.

Polar like a radar screen: north (0°) up, east (90°) right, the distance of
the fix from the true position as radius. Every fix leaves a Gaussian spot;
older spots fade with exp(−age / τ), so the picture shows where the
solutions have been lately and how far they scatter. The newest fix is
drawn on top as a dot (in the user interface).

Only numbers here (no Qt): the user interface draws the image, the rings and
the spokes.
"""

from __future__ import annotations

import math
from typing import Optional, Sequence, Tuple

import numpy as np


def parse_position(text: str) -> Optional[Tuple[float, float, float]]:
    """'lat, lon[, height]' in decimal degrees and metres (ellipsoid) → tuple.
    Empty text → None; anything malformed raises ValueError."""
    text = (text or "").strip()
    if not text:
        return None
    parts = [p for p in text.replace(";", ",").replace(" ", ",").split(",") if p]
    if len(parts) not in (2, 3):
        raise ValueError("expected 'latitude, longitude[, height]'")
    lat, lon = float(parts[0]), float(parts[1])
    h = float(parts[2]) if len(parts) == 3 else 0.0
    if not (-90 <= lat <= 90 and -180 <= lon <= 180 and -500 <= h <= 10000):
        raise ValueError("latitude −90…90°, longitude −180…180°, height −500…10000 m")
    return lat, lon, h


def deviations(ecef: np.ndarray, ref: Tuple[float, float, float]) -> np.ndarray:
    """East, north, up [m] of fixes (rows of ECEF) relative to the reference."""
    from .position import enu_matrix, lla_to_ecef
    r = enu_matrix(ref[0], ref[1])
    return (np.atleast_2d(ecef) - lla_to_ecef(*ref)) @ r.T


def nice_radius(d: float, minimum: float = 4.0) -> float:
    """Smallest of 1, 2, 4 × 10^k metres that holds the distance d (the four
    rings at a quarter each then get round values)."""
    d = max(d, minimum)
    k = 10 ** math.floor(math.log10(d))
    for f in (1, 2, 4, 10):
        if f * k >= d:
            return f * k
    return 10 * k


SIGMA_RANGE_MIN = 1.5            # floor of the pseudorange error per epoch [m]


def horizontal_sigma(sol) -> float:
    """Estimated horizontal 1-σ error of one fix [m]: HDOP × σ of the
    pseudoranges, σ from the epoch's residuals (RMS with n − 4 degrees of
    freedom), at least SIGMA_RANGE_MIN."""
    res = [r for r in (getattr(sol, "residuals", None) or {}).values()
           if r is not None and math.isfinite(r)]
    n = len(res)
    s = math.sqrt(sum(r * r for r in res) / (n - 4)) if n > 4 else 0.0
    hdop = (getattr(sol, "dop", None) or {}).get("hdop", 2.0)
    if not math.isfinite(hdop):
        hdop = 10.0
    return float(hdop * max(s, SIGMA_RANGE_MIN))


TAU_LIVE = 4.0                   # fading time constant in live operation [s]


def cloud_sigma(sigmas: Sequence[float], ages: Sequence[float], tau: float = TAU_LIVE) -> float:
    """Size of the cloud [m], following the σ of the fixes in time order: when σ
    grows the cloud grows at once; when σ shrinks the cloud shrinks towards
    it with exp(−Δt/τ), i.e. about τ late (peak hold with decay)."""
    s = np.asarray(sigmas, dtype=float)
    a = np.asarray(ages, dtype=float)
    ok = np.isfinite(s) & np.isfinite(a)
    if not ok.any():
        return float(s[-1]) if len(s) else 0.0
    s, a = s[ok], a[ok]
    order = np.argsort(-a, kind="stable")              # oldest first
    cloud, last = None, None
    for si, ai in zip(s[order], a[order]):
        if cloud is None or si >= cloud:
            cloud = si
        else:
            cloud = si + (cloud - si) * math.exp(-max(last - ai, 0.0) / max(tau, 1e-6))
        last = ai
    return float(cloud)


def heat(en: np.ndarray, ages: np.ndarray, radius: float, n: int = 201,
         tau: float = TAU_LIVE, spread: float = 0.09, gamma: float = 0.6,
         sigmas: Optional[Sequence[float]] = None, floor: float = 0.03) -> np.ndarray:
    """Image [n, n] (row 0 = south, column 0 = west) of the fading cloud, 0…1.

    en: east/north [m] of the fixes, ages: their age [s]. Each fix adds a
    Gaussian of width spread·radius, weighted with exp(−age/τ); outside the
    radar circle the image is 0. Scaled to its maximum; values below floor
    become black (the circle stays dark away from the fixes), the rest is
    raised to the power gamma < 1: a bright core with a soft, short halo.

    sigmas: estimated horizontal error of each fix [m] (horizontal_sigma). All
    spots then share one size (cloud_sigma): it grows at once with the ±σ
    circle of the newest fix and shrinks behind it with a delay of about τ.
    The visible edge of a spot (where it falls to floor) lies at that
    distance."""
    en = np.atleast_2d(np.asarray(en, dtype=float))
    w = np.exp(-np.asarray(ages, dtype=float) / max(tau, 1e-6))
    fresh = w > 0.01                                    # older than 4.6 τ: gone
    if sigmas is None:
        sig = np.full(len(w), spread * radius)
    else:
        edge = math.sqrt(-2.0 * math.log(floor))        # Gaussian = floor at edge·width
        s = cloud_sigma(sigmas, ages, tau)
        sig = np.full(len(w), float(np.clip(s / edge, 0.02 * radius, radius)))
    keep = fresh
    en, w, sig = en[keep], w[keep], sig[keep]
    axis = np.linspace(-radius, radius, n)
    img = np.zeros((n, n))
    if len(w):
        s2 = (2.0 * sig ** 2)[:, None]
        gx = np.exp(-(axis[None, :] - en[:, 0:1]) ** 2 / s2)        # [k, n] east
        gy = np.exp(-(axis[None, :] - en[:, 1:2]) ** 2 / s2)        # [k, n] north
        img = (gy * w[:, None]).T @ gx                              # [n north, n east]
        peak = img.max()
        if peak > 0:
            img = np.clip((img / peak - floor) / (1.0 - floor), 0.0, 1.0) ** gamma
    xx, yy = np.meshgrid(axis, axis)
    img[xx ** 2 + yy ** 2 > radius ** 2] = 0.0
    return img


def summary(enu: np.ndarray, sigmas: Optional[Sequence[float]] = None) -> dict:
    """Newest deviation (distance, bearing) and statistics of all fixes."""
    enu = np.atleast_2d(enu)
    e, n, u = enu[-1]
    hor = np.hypot(enu[:, 0], enu[:, 1])
    return {"distance_m": float(math.hypot(e, n)),
            "bearing_deg": float(math.degrees(math.atan2(e, n)) % 360),
            "up_m": float(u), "mean_distance_m": float(hor.mean()),
            "cep50_m": float(np.median(hor)), "r95_m": float(np.percentile(hor, 95)),
            "mean_offset_m": [float(v) for v in enu.mean(axis=0)],
            "sigma_m": None if sigmas is None or not len(sigmas) else float(sigmas[-1])}
