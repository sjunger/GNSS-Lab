"""BeiDou Global Ionospheric delay correction Model (BDGIM), stage 7.

Single-frequency ionospheric correction of BDS-3, broadcast in B-CNAV1
subframe 3, page type 1: nine coefficients α1…α9 [TECU] of a modified
spherical harmonic expansion in a sun-fixed geomagnetic frame. A further
17 coefficients are not broadcast: they follow from a fixed table of
periodic terms (ICD table 7-12). Source: BDS-SIS-ICD-B1C-1.0, section 7.8.
"""

from __future__ import annotations

import math
from functools import lru_cache
from typing import Dict, Optional

import numpy as np

RE = 6378.0e3                         # mean Earth radius of the model [m]
H_ION = 400.0e3                       # height of the single layer [m]
LAT_POLE = math.radians(80.27)        # north geomagnetic pole
LON_POLE = math.radians(-72.58)
F_B1C = 1575.42e6
GPS_EPOCH_MJD = 44244                 # 6 January 1980

# degree/order of the broadcast terms α1…α9 (ICD table 7-11)
NM_BROADCAST = ((0, 0), (1, 0), (1, 1), (1, -1), (2, 0), (2, 1), (2, -1), (2, 2), (2, -2))
# degree/order of the predicted terms β1…β17 (ICD table 7-12)
NM_PREDICTED = ((3, 0), (3, 1), (3, -1), (3, 2), (3, -2), (3, 3), (3, -3), (4, 0), (4, 1),
                (4, -1), (4, 2), (4, -2), (5, 0), (5, 1), (5, -1), (5, 2), (5, -2))
# ICD table 7-12: a0,j, then (a_k,j, b_k,j, T_k [days]) for k = 1…12
A0 = (-0.61, -1.31, -2.00, -0.03, 0.15, -0.48, -0.40, 2.28, -0.16, -0.21, -0.10, -0.13, 0.21,
      0.68, 1.06, 0.0, -0.12)
_Z8 = (0.0,) * 9
PERIODIC = (
    ((-0.51, -0.43, 0.34, -0.01, 0.17, 0.02, -0.06, 0.30, 0.44, -0.28, -0.31, -0.17, 0.04, 0.39,
      -0.12, 0.12, 0.0),
     (0.23, -0.20, -0.31, 0.16, -0.03, 0.02, 0.04, 0.18, 0.34, 0.45, 0.19, -0.25, -0.12, 0.18,
      0.40, -0.09, 0.21), 1.0),
    ((-0.06, -0.05, 0.06, 0.17, 0.15, 0.0, 0.11, -0.05, -0.16, 0.02, 0.11, 0.04, 0.12, 0.07,
      0.02, -0.14, -0.14),
     (0.02, -0.08, -0.06, -0.11, 0.15, -0.14, 0.01, 0.01, 0.04, -0.14, -0.05, 0.08, 0.08,
      -0.01, 0.01, 0.11, -0.12), 0.5),
    ((0.01, -0.03, 0.01, -0.01, 0.05, -0.03, 0.05, -0.03, -0.01, 0.0, -0.08, -0.04, 0.0, -0.02,
      -0.03, 0.0, -0.03),
     (0.0, -0.02, -0.03, -0.05, -0.01, -0.07, -0.03, -0.01, 0.02, -0.01, 0.03, -0.10, 0.01,
      0.05, -0.01, 0.04, 0.00), 0.33),
    ((-0.01, 0.0, 0.01, 0.0, 0.01, 0.0, -0.01, -0.01) + _Z8,
     (0.0, -0.02, 0.01, 0.0, -0.01, 0.01, 0.0, -0.02) + _Z8, 14.6),
    ((0.0, 0.0, 0.03, 0.01, 0.02, 0.01, 0.0, -0.02) + _Z8,
     (0.01, 0.0, 0.0, 0.01, 0.0, 0.0, 0.0, 0.0) + _Z8, 27.0),
    ((-0.19, -0.02, 0.12, -0.10, 0.06, 0.0, -0.02, -0.08, -0.02, -0.07, 0.01, 0.03, 0.15, 0.06,
      -0.05, -0.03, -0.10),
     (-0.09, 0.07, 0.03, 0.06, 0.09, 0.01, 0.02, 0.0, -0.04, -0.02, -0.01, 0.01, -0.10, 0.0,
      -0.01, 0.02, 0.05), 121.6),
    ((-0.18, 0.06, -0.55, -0.02, 0.09, -0.08, 0.0, 0.86, -0.18, -0.05, -0.07, 0.04, 0.14, -0.03,
      0.37, -0.11, -0.12),
     (0.15, -0.31, 0.13, 0.05, -0.09, -0.03, 0.06, -0.36, 0.08, 0.05, 0.06, -0.02, -0.05, 0.06,
      -0.20, 0.04, 0.07), 182.51),
    ((1.09, -0.14, -0.21, 0.52, 0.27, 0.0, 0.11, 0.17, 0.23, 0.35, -0.05, 0.02, -0.60, 0.02,
      0.01, 0.27, 0.32),
     (0.50, -0.08, -0.38, 0.36, 0.14, 0.04, 0.0, 0.25, 0.17, 0.27, -0.03, -0.03, -0.32, -0.10,
      0.20, 0.10, 0.30), 365.25),
    ((-0.34, -0.09, -1.22, 0.05, 0.15, -0.29, -0.17, 1.58, -0.06, -0.15, 0.00, 0.13, 0.28, -0.08,
      0.62, -0.01, -0.04),
     (0.0, -0.11, -0.22, 0.01, 0.02, -0.03, -0.01, 0.49, -0.03, -0.02, 0.01, 0.02, 0.04, -0.04,
      0.16, -0.02, -0.01), 4028.71),
    ((-0.13, 0.07, -0.37, 0.05, 0.06, -0.11, -0.07, 0.46, 0.00, -0.04, 0.01, 0.07, 0.09, -0.05,
      0.15, -0.01, 0.01),
     (0.05, 0.03, 0.07, 0.02, -0.01, 0.03, 0.02, -0.04, -0.01, -0.01, 0.02, 0.03, 0.02, -0.04,
      -0.04, -0.01, 0.0), 2014.35),
    ((-0.06, 0.13, -0.07, 0.03, 0.02, -0.05, -0.05, 0.01) + _Z8,
     (0.03, -0.02, 0.04, -0.01, -0.03, 0.02, 0.01, 0.04) + _Z8, 1342.90),
    ((-0.03, 0.08, -0.01, 0.04, 0.01, -0.02, -0.02, -0.04) + _Z8,
     (0.04, -0.02, -0.04, 0.00, -0.01, 0.0, 0.01, 0.07) + _Z8, 1007.18),
)
assert len(A0) == 17 and all(len(a) == 17 and len(b) == 17 for a, b, _ in PERIODIC)


def mjd_from_gps(week: int, tow: float) -> float:
    """Modified Julian Date of a GPS time (week count, second of week)."""
    return GPS_EPOCH_MJD + week * 7 + tow / 86400.0


@lru_cache(maxsize=64)
def _norm(n: int, m: int) -> float:
    """N_n,m of ICD equation (7-12)."""
    return math.sqrt(math.factorial(n - m) * (2 * n + 1) * (1 if m == 0 else 2)
                     / math.factorial(n + m))


def _legendre(n: int, m: int, x: float) -> float:
    """Classic Legendre function P_n,m(x) by the recursion of ICD (7-13)."""
    pmm = 1.0
    if m > 0:
        dfact = 1.0
        for k in range(1, 2 * m, 2):
            dfact *= k                                # (2m − 1)!!
        pmm = dfact * (1.0 - x * x) ** (m / 2.0)
    if n == m:
        return pmm
    pm1 = x * (2 * m + 1) * pmm                       # P_{m+1,m}
    if n == m + 1:
        return pm1
    p2, p1 = pmm, pm1
    for k in range(m + 2, n + 1):
        p = ((2 * k - 1) * x * p1 - (k + m - 1) * p2) / (k - m)
        p2, p1 = p1, p
    return p1


def _term(n: int, m: int, sin_lat: float, lon: float) -> float:
    p = _norm(n, abs(m)) * _legendre(n, abs(m), sin_lat)
    return p * math.cos(m * lon) if m >= 0 else p * math.sin(-m * lon)


def predicted_betas(mjd: float) -> np.ndarray:
    """β1…β17 [TECU] at the odd hour t_p nearest to the epoch (ICD 7-15)."""
    day = math.floor(mjd)
    hour = (mjd - day) * 24.0
    odd = 2 * math.floor(hour / 2.0) + 1                       # 1, 3, … 23
    tp = day + odd / 24.0
    beta = np.array(A0, dtype=float)
    for a, b, period in PERIODIC:
        w = 2 * math.pi / period
        beta += np.array(a) * math.cos(w * tp) + np.array(b) * math.sin(w * tp)
    return beta


def pierce_point(lat: float, lon: float, az: float, el: float) -> tuple:
    """Geographic latitude and longitude of the ionospheric pierce point [rad]
    (ICD 7-7, 7-8); lat, lon, az, el in rad."""
    psi = math.pi / 2 - el - math.asin(RE / (RE + H_ION) * math.cos(el))
    lat_g = math.asin(math.sin(lat) * math.cos(psi) + math.cos(lat) * math.sin(psi) * math.cos(az))
    lon_g = lon + math.atan2(math.sin(psi) * math.sin(az) * math.cos(lat),
                             math.cos(psi) - math.sin(lat) * math.sin(lat_g))
    return lat_g, lon_g


def vtec(alpha: Dict[str, float], lat_g: float, lon_g: float, mjd: float) -> float:
    """Vertical TEC [TECU] at a pierce point (ICD 7-9 to 7-16)."""
    # geomagnetic, then sun-fixed coordinates
    lat_m = math.asin(math.sin(LAT_POLE) * math.sin(lat_g)
                      + math.cos(LAT_POLE) * math.cos(lat_g) * math.cos(lon_g - LON_POLE))
    lon_m = math.atan2(math.cos(lat_g) * math.sin(lon_g - LON_POLE) * math.cos(LAT_POLE),
                       math.sin(LAT_POLE) * math.sin(lat_m) - math.sin(lat_g))
    s_lon = math.pi * (1 - 2 * (mjd - math.floor(mjd)))       # mean longitude of the sun
    lon_s = lon_m - math.atan2(math.sin(s_lon - LON_POLE),
                               math.sin(LAT_POLE) * math.cos(s_lon - LON_POLE))
    x = math.sin(lat_m)
    a0 = sum(b * _term(n, m, x, lon_s) for b, (n, m) in zip(predicted_betas(mjd), NM_PREDICTED))
    return a0 + sum(alpha[f"alpha{i + 1}"] * _term(n, m, x, lon_s)
                    for i, (n, m) in enumerate(NM_BROADCAST))


def delay(alpha: Optional[Dict[str, float]], lat_deg: float, lon_deg: float, az_deg: float,
          el_deg: float, mjd: float, f_hz: float = F_B1C) -> float:
    """Slant ionospheric delay [m] on the carrier f_hz (ICD 7-6, 7-17).
    alpha: α1…α9 from B-CNAV1 page type 1 (None → 0 [m])."""
    if not alpha:
        return 0.0
    lat, lon = math.radians(lat_deg), math.radians(lon_deg)
    az, el = math.radians(az_deg), math.radians(max(el_deg, 0.0))
    lat_g, lon_g = pierce_point(lat, lon, az, el)
    tec = max(vtec(alpha, lat_g, lon_g, mjd), 0.0)
    mf = 1.0 / math.sqrt(1.0 - (RE / (RE + H_ION) * math.cos(el)) ** 2)
    return mf * 40.28e16 / f_hz ** 2 * tec
