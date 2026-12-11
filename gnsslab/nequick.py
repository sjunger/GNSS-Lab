"""NeQuick G – the ionosphere model of Galileo for single-frequency users.

Galileo broadcasts three coefficients (ai0, ai1, ai2, I/NAV word 5). From them
the Effective Ionisation Level Az = ai0 + ai1·μ + ai2·μ² follows at the
receiver's modified dip latitude μ (MODIP). NeQuick G builds with Az an
electron density profile (E, F1 and F2 layer as Epstein layers, topside with
height-dependent thickness) whose anchor values come from the monthly ITU-R
(CCIR) maps of foF2 and M(3000)F2, and integrates it along the signal path
from the receiver to the satellite: slant TEC in TECU.

Specification: European GNSS (Galileo) Open Service, Ionospheric Correction
Algorithm for Galileo Single Frequency Users, issue 1.2, September 2016.
This module follows the reference implementation of the European Commission's
Joint Research Centre (NeQuickG JRC, © European Union 2019, released under the
European Union Public Licence EUPL v1.2; https://github.com/odrisci/NeQuickJRC)
step by step, ported to Python. The EUPL v1.2 lists the GNU GPL v3 as a
compatible licence (appendix), under which GNSS-Lab is distributed.

The model needs the MODIP grid (modip2001_wrapped.asc) and the twelve CCIR
files (ccir11 … ccir22) of the reference implementation. They are looked for
in gnsslab/data/nequick, in $GNSSLAB_NEQUICK_DIR and in ~/.gnsslab/nequick.

Checked against the benchmark of the reference implementation (high, medium
and low solar activity, 3 × 36 rays): see tests/test_nequick.py.
"""

from __future__ import annotations

import math
import os
from functools import lru_cache
from typing import Optional, Sequence

import numpy as np

RE_KM = 6371.2
DR = math.pi / 180.0
CHI0 = 86.23292796211615
F_E1 = 1575.42e6
TECU_M_E1 = 40.3e16 / F_E1 ** 2        # metres of delay per TECU on E1/L1


# ------------------------------------------------------------------ data files

def data_dirs() -> list:
    here = os.path.join(os.path.dirname(__file__), "data", "nequick")
    out = [here]
    if os.environ.get("GNSSLAB_NEQUICK_DIR"):
        out.insert(0, os.environ["GNSSLAB_NEQUICK_DIR"])
    out.append(os.path.expanduser("~/.gnsslab/nequick"))
    return out


def _find(name: str, sub: str = "") -> Optional[str]:
    for d in data_dirs():
        for cand in (os.path.join(d, sub, name), os.path.join(d, name)):
            if os.path.isfile(cand):
                return cand
    return None


def available() -> bool:
    return _find("modip2001_wrapped.asc", "modip") is not None and \
        all(_find(f"ccir{m + 10}.txt", "ccir") is not None for m in range(1, 13))


@lru_cache(maxsize=1)
def _modip_grid() -> np.ndarray:
    p = _find("modip2001_wrapped.asc", "modip")
    if p is None:
        raise FileNotFoundError("NeQuick G: MODIP grid modip2001_wrapped.asc not found in "
                                + ", ".join(data_dirs()))
    g = np.loadtxt(p).ravel()
    return g.reshape(39, 39)


@lru_cache(maxsize=12)
def _ccir(month: int):
    p = _find(f"ccir{month + 10}.txt", "ccir")
    if p is None:
        raise FileNotFoundError(f"NeQuick G: ccir{month + 10}.txt not found in "
                                + ", ".join(data_dirs()))
    v = np.array(open(p).read().split(), dtype=float)
    n2 = 2 * 76 * 13
    f2 = v[:n2].reshape(2, 76, 13)
    fm3 = v[n2:n2 + 2 * 49 * 9].reshape(2, 49, 9)
    return f2, fm3


# ------------------------------------------------------------------ helpers

def _exp(x: float) -> float:
    if x > 80.0:
        return 5.5406e34
    if x < -80.0:
        return 1.8049e-35
    return math.exp(x)


def _join(f1: float, f2: float, alpha: float, x: float) -> float:
    t = _exp(alpha * x)
    return (f1 * t + f2) / (t + 1.0)


def _interp3(z: Sequence[float], x: float) -> float:
    """Third-order interpolation on 4 equidistant points, x in [0, 1) between z1, z2."""
    if abs(x) < 5e-11:
        return z[1]
    s12, d21 = z[2] + z[1], z[2] - z[1]
    s30, d30 = z[3] + z[0], (z[3] - z[0]) / 3.0
    c = (9 * s12 - s30, 9 * d21 - d30, s30 - s12, d30 - d21)
    d = 2 * x - 1
    r = 0.0
    for k in (3, 2, 1, 0):
        r = r * d + c[k]
    return r / 16.0


def modip(lat: float, lon: float) -> float:
    """Modified dip latitude μ [deg] at (lat, lon) [deg]."""
    if lat <= -90.0:
        return -90.0
    if lat >= 90.0:
        return 90.0
    g = _modip_grid()
    lon = math.fmod(lon + 360.0, 360.0)
    a = (lon + 180.0) / 10.0
    li = math.floor(a)
    y = a - li
    li = int(li)
    if li < 0:
        li += 36
    elif li >= 36:
        li -= 36
    b = (lat + 90.0) / 5.0
    lai = int(math.floor(b - 1e-6))
    x = b - lai
    pts = []
    for k in range(4):
        col = li + k
        pts.append(_interp3([g[lai + j, col] for j in range(4)], x))
    return _interp3(pts, y)


def effective_ionisation(ai: Sequence[float], mu: float) -> float:
    """Az [sfu] from the broadcast coefficients (spec 2.5.4.4, 3.1, 3.3)."""
    if all(abs(a) < 1e-7 for a in ai):
        return 63.7
    az = ai[0] + ai[1] * mu + ai[2] * mu * mu
    return min(400.0, max(0.0, az))


def sunspots(az: float) -> float:
    return math.sqrt(167273.0 + (az - 63.7) * 1123.6) - 408.99


# ------------------------------------------------------------------ model

class _Model:
    """Electron density for one month, UT and Az (receiver MODIP)."""

    def __init__(self, month: int, ut: float, az: float):
        self.month, self.ut, self.az = month, ut, az
        self.azr = sunspots(az)
        f2, fm3 = _ccir(month)
        s = self.azr / 100.0
        af2 = f2[0] * (1 - s) + f2[1] * s
        am3 = fm3[0] * (1 - s) + fm3[1] * s
        t = (15.0 * ut - 180.0) * DR
        k6 = np.arange(1, 7)
        k4 = np.arange(1, 5)
        self.cf2 = af2[:, 0] + af2[:, 1:13:2] @ np.sin(k6 * t) + af2[:, 2:13:2] @ np.cos(k6 * t)
        self.cm3 = am3[:, 0] + am3[:, 1:9:2] @ np.sin(k4 * t) + am3[:, 2:9:2] @ np.cos(k4 * t)
        # solar declination (mid-month)
        dy = 30.5 * month - 15.0 + (18.0 - ut) / 24.0
        am = (0.9856 * dy - 3.289) * DR
        al = am + (1.916 * math.sin(am) + 0.020 * math.sin(2 * am) + 282.634) * DR
        self.sdec = 0.39782 * math.sin(al)
        self.cdec = math.sqrt(1 - self.sdec ** 2)
        self.seas = {1: -1, 2: -1, 11: -1, 12: -1, 3: 0, 4: 0, 9: 0, 10: 0}.get(month, 1)

    @staticmethod
    def _legendre(c, grades, mu, lon_rad, cos_lat):
        sm = math.sin(mu * DR)
        mc = [1.0]
        for _ in range(11):
            v = mc[-1] * sm
            mc.append(0.0 if abs(v) <= 1e-30 else v)
        p = sum(c[i] * mc[i] for i in range(grades[0]))
        idx = grades[0]
        lat_c = cos_lat
        for i in range(1, len(grades)):
            cs, sn = math.cos(i * lon_rad), math.sin(i * lon_rad)
            for j in range(grades[i]):
                p += mc[j] * lat_c * (c[idx] * cs + c[idx + 1] * sn)
                idx += 2
            lat_c *= cos_lat
        return p

    def profile(self, lat: float, lon: float) -> dict:
        mu = modip(lat, lon)
        lon = math.fmod(lon + 360.0, 360.0)
        slat, clat = math.sin(lat * DR), math.cos(lat * DR)
        # E layer
        lt = self.ut + lon / 15.0
        lt = lt + 24 if lt < 0 else (lt - 24 if lt >= 24 else lt)
        cchi = slat * self.sdec + clat * self.cdec * math.cos(math.pi * (12 - lt) / 12)
        chi = math.degrees(math.atan2(math.sqrt(max(0.0, 1 - cchi * cchi)), cchi))
        chieff = _join(90 - 0.24 * _exp(20 - 0.2 * chi), chi, 12, chi - CHI0)
        ee = _exp(0.3 * lat)
        sfac = self.seas * (ee - 1) / (ee + 1)
        foe = (1.112 - 0.019 * sfac) * math.sqrt(math.sqrt(self.az))
        foe *= _exp(math.log(math.cos(chieff * DR)) * 0.3)
        foe = math.sqrt(foe * foe + 0.49)
        nme = 0.124 * foe * foe
        # F2 layer
        lonr = lon * DR
        fof2 = self._legendre(self.cf2, (12, 12, 9, 5, 2, 1, 1, 1, 1), mu, lonr, clat)
        m3 = max(1.0, self._legendre(self.cm3, (7, 8, 6, 3, 2, 1, 1), mu, lonr, clat))
        nmf2 = 0.124 * fof2 * fof2
        # F1 layer
        fof1 = _join(1.4 * foe, 0.0, 1000.0, foe - 2)
        fof1 = _join(0.0, fof1, 1000.0, foe - fof1)
        fof1 = _join(fof1, 0.85 * fof1, 60.0, 0.85 * fof2 - fof1)
        if fof1 < 1e-6:
            fof1 = 0.0
        nmf1 = 0.124 * fof1 * fof1
        # peak heights
        num = 1490.0 * m3 * math.sqrt((0.0196 * m3 * m3 + 1) / (1.2967 * m3 * m3 - 1))
        den = m3 - 0.012
        if foe >= 1e-30:
            r = _join(fof2 / foe, 1.75, 20.0, fof2 / foe - 1.75)
            den += 0.253 / (r - 1.215)
        hmf2 = num / den - 176.0
        hme = 120.0
        hmf1 = (hme + hmf2) / 2
        # thicknesses
        grad = 0.01 * math.exp(-3.467 + 0.857 * math.log(fof2 * fof2) + 2.02 * math.log(m3))
        b2bot = 0.385 * nmf2 / grad
        b1top = 0.3 * (hmf2 - hmf1)
        b1bot = 0.5 * (hmf1 - hme)
        betop = max(b1bot, 7.0)
        bebot = 5.0
        # amplitudes
        a1 = 4.0 * nmf2

        def amp_at(a, hm, bbot, btop, h):
            th = bbot if hm > h else btop
            e = _exp((h - hm) / th)
            return 4.0 * (a * e / (e + 1) ** 2)
        e_sub = 4.0 * nme - amp_at(a1, hmf2, b2bot, math.inf, hme)
        if fof1 >= 0.5:
            f1_sub = 4.0 * nmf1 - amp_at(a1, hmf2, b2bot, math.inf, hmf1)
            a3 = 4.0 * nme
            for _ in range(5):
                a2 = f1_sub - amp_at(a3, hme, bebot, betop, hmf1)
                a2 = _join(a2, 0.8 * nmf1, 1.0, a2 - 0.8 * nmf1)
                a3 = e_sub - amp_at(a2, hmf1, b1bot, b1top, hme)
        else:
            a2 = 0.0
            a3 = e_sub
        a3 = _join(a3, 0.05, 60.0, a3 - 0.005)
        # topside thickness
        if 3 < self.month < 10:
            k = 6.705 - 0.014 * self.azr - 0.008 * hmf2
        else:
            k = -7.77 + 0.097 * (hmf2 / b2bot) ** 2 + 0.153 * nmf2
        k = _join(k, 2.0, 1.0, k - 2.0)
        k = _join(8.0, k, 1.0, k - 8.0)
        h0 = k * b2bot
        xx = (h0 - 150.0) / 100.0
        h0 /= (0.041163 * xx - 0.183981) * xx + 1.424472
        return {"hmf2": hmf2, "hmf1": hmf1, "hme": hme, "a1": a1, "a2": a2, "a3": a3,
                "b2bot": b2bot, "b1top": b1top, "b1bot": b1bot, "betop": betop,
                "bebot": bebot, "h0": h0, "nmf2": None, "fof2": fof2, "m3": m3,
                "foe": foe, "fof1": fof1, "modip": mu}

    @staticmethod
    def _bottom(p: dict, h: float) -> float:
        b_f2 = p["b2bot"]
        b_f1 = p["b1top"] if h > p["hmf1"] else p["b1bot"]
        b_e = p["betop"] if h > p["hme"] else p["bebot"]
        hh = max(100.0, h)
        a_f2 = (hh - p["hmf2"]) / b_f2
        a_f1 = (hh - p["hmf1"]) / b_f1
        a_e = (hh - p["hme"]) / b_e
        t = math.exp(10.0 / (1.0 * abs(hh - p["hmf2"]) + 1.0))
        a_f1 *= t
        a_e *= t
        terms = []
        for a, amp, b in ((a_f2, p["a1"], b_f2), (a_f1, p["a2"], b_f1), (a_e, p["a3"], b_e)):
            big = abs(a) > 25.0
            e = math.exp(a) if a < 700 else math.inf
            s = 0.0 if big else amp * e / (e + 1) ** 2
            ds = 0.0 if big else ((1 - e) / (1 + e)) / b
            terms.append((s, ds))
        s_sum = sum(s for s, _ in terms)
        if h >= 100.0:
            n = s_sum
        else:
            s_ds = sum(s * ds for s, ds in terms)
            bc = 1.0 - (s_ds / s_sum) * 10.0
            z = (h - 100.0) / 10.0
            n = s_sum * _exp(1 - (bc * z + _exp(-z)))
        return 1e11 * n

    def density(self, p: dict, h: float) -> float:
        """Electron density [m⁻³] at height h [km] of the profile p."""
        if h > p["hmf2"]:
            dh = h - p["hmf2"]
            g = 0.125 * dh
            t = _exp(dh / (p["h0"] * (1 + 100 * g / (100 * p["h0"] + g))))
            t = 1.0 / t if t > 1e11 else t / (1 + t) ** 2
            if p["nmf2"] is None:
                p["nmf2"] = self._bottom(p, p["hmf2"])
            return 4.0 * t * p["nmf2"]
        return self._bottom(p, h)


# ------------------------------------------------------------------ ray and integration

_XK = np.array([0.991455371120812639206854697526329, 0.949107912342758524526189684047851,
                0.864864423359769072789712788640926, 0.741531185599394439863864773280788,
                0.586087235467691130294144838258730, 0.405845151377397166906606412076961,
                0.207784955007898467600689403773245])
XI = np.concatenate([-_XK, [0.0], _XK[::-1]])
_WK = [0.022935322010529224963732008058970, 0.063092092629978553290700663189204,
       0.104790010322250183839876322541518, 0.140653259715525918745189590510238,
       0.169004726639267902826583426598550, 0.190350578064785409913256402421014,
       0.204432940075298892414161999234649, 0.209482141084727828012999174891714]
WI = np.array(_WK + _WK[-2::-1])
_WG = [0.129484966168869693270611432679082, 0.279705391489276667901467771423780,
       0.381830050505118944950369775488975, 0.417959183673469387755102040816327]
WG = np.array(_WG + _WG[-2::-1])


class _Ray:
    def __init__(self, rx, sat):
        (self.lat1, self.lon1, self.h1), (self.lat2, self.lon2, self.h2) = rx, sat
        self.r1, self.r2 = RE_KM + self.h1, RE_KM + self.h2
        self.vertical = abs(self.lat1 - self.lat2) < 1e-5 and \
            abs(math.fmod(self.lon1 + 360, 360) - math.fmod(self.lon2 + 360, 360)) < 1e-5
        if self.vertical:
            return
        p1, p2 = self.lat1 * DR, self.lat2 * DR
        l1 = math.fmod(self.lon1 + 360, 360) * DR
        l2 = math.fmod(self.lon2 + 360, 360) * DR
        dl = l2 - l1
        cd = math.sin(p1) * math.sin(p2) + math.cos(p1) * math.cos(p2) * math.cos(dl)
        sd = math.sqrt(max(0.0, 1 - cd * cd))
        zen = math.atan2(sd, cd - self.r1 / self.r2)
        self.rp = self.r1 * math.sin(zen)
        if abs(zen) > math.pi / 2 and self.rp < RE_KM:
            raise ValueError("NeQuick G: ray below the Earth's surface")
        if self.rp < 0.1:
            self.vertical = True
            return
        ss = math.sin(dl) * math.cos(p2) / sd
        cs = ((math.sin(p2) - cd * math.sin(p1)) / sd) / math.cos(p1)
        dp = math.pi / 2 - zen
        sinlat = math.sin(p1) * math.cos(dp) - math.cos(p1) * math.sin(dp) * cs
        self.latp = math.atan2(sinlat, math.sqrt(1 - sinlat * sinlat))
        slamp = -ss * math.sin(dp) / math.cos(self.latp)
        clamp = ((math.cos(dp) - math.sin(p1) * math.sin(self.latp)) / math.cos(p1)) \
            / math.cos(self.latp)
        self.lonp = math.atan2(slamp, clamp) + l1
        # azimuth at the perigee towards the satellite
        if abs(abs(math.degrees(self.latp)) - 90.0) < 1e-10:
            self.saz, self.caz = 0.0, (-1.0 if self.latp > 0 else 1.0)
        else:
            d = l2 - self.lonp
            cpsi = math.sin(self.latp) * math.sin(p2) + \
                math.cos(self.latp) * math.cos(p2) * math.cos(d)
            spsi = math.sqrt(max(0.0, 1 - cpsi * cpsi))
            self.saz = math.cos(p2) * math.sin(d) / spsi
            self.caz = (math.sin(p2) - math.sin(self.latp) * cpsi) / (spsi * math.cos(self.latp))
        self.s1 = math.sqrt(abs(self.r1 ** 2 - self.rp ** 2))
        self.s2 = math.sqrt(abs(self.r2 ** 2 - self.rp ** 2))

    def point(self, s: float):
        """(lat, lon, height) of the point at distance s from the perigee."""
        r = math.sqrt(s * s + self.rp * self.rp)
        h = max(0.0, r - RE_KM)
        tan_d = s / self.rp
        cdl = 1 / math.sqrt(1 + tan_d * tan_d)
        sdl = tan_d * cdl
        sp, cp = math.sin(self.latp), math.cos(self.latp)
        slat = sp * cdl + cp * sdl * self.caz
        clat = math.sqrt(max(0.0, 1 - slat * slat))
        lat = math.atan2(slat, clat)
        dlam = math.atan2(sdl * self.saz * cp, cdl - sp * slat)
        return math.degrees(lat), math.degrees(dlam + self.lonp), h

    def dist(self, h: float) -> float:
        return h if self.vertical else math.sqrt(abs((RE_KM + h) ** 2 - self.rp ** 2))


def _gk(f, a: float, b: float, tol: float, level: int = 0) -> float:
    mid, half = (a + b) / 2, (b - a) / 2
    v = np.array([f(mid + half * x) for x in XI])
    k15 = half * float(v @ WI)
    g7 = half * float(v[1::2] @ WG)
    if abs(k15 - g7) <= tol or abs(k15 - g7) <= tol * abs(k15) or level == 50:
        return k15
    return _gk(f, a, a + half, tol, level + 1) + _gk(f, a + half, b, tol, level + 1)


def stec(ai: Sequence[float], month: int, ut_hours: float,
         rx: tuple, sat: tuple) -> float:
    """Slant TEC [TECU] between receiver rx = (lat, lon [deg], height [m]) and satellite
    sat = (lat, lon [deg], height [m]) at month (1–12) and UT [h]."""
    rx_km = (rx[0], rx[1], rx[2] / 1000.0)
    sat_km = (sat[0], sat[1], sat[2] / 1000.0)
    mu = modip(rx_km[0], rx_km[1])
    az = effective_ionisation(ai, mu)
    m = _Model(int(month), float(ut_hours), az)
    ray = _Ray(rx_km, sat_km)
    if ray.vertical:
        prof = m.profile(rx_km[0], rx_km[1])
        f = lambda h: m.density(prof, h)           # noqa: E731
    else:
        def f(s):
            lat, lon, h = ray.point(s)
            return m.density(m.profile(lat, lon), h)
    h1, h2 = rx_km[2], sat_km[2]
    p0 = ray.dist(max(0.0, h1))
    pr, ps = ray.dist(h1), ray.dist(h2)
    if h2 <= 1000.0:
        tec = _gk(f, p0, ps, 0.001)
    elif h2 <= 2000.0:
        if h1 >= 1000.0:
            tec = _gk(f, pr, ps, 0.001)
        else:
            q1 = ray.dist(1000.0)
            tec = _gk(f, p0, q1, 0.001) + _gk(f, q1, ps, 0.01)
    elif h1 >= 2000.0:
        tec = _gk(f, pr, ps, 0.01)
    elif h1 >= 1000.0:
        q2 = ray.dist(2000.0)
        tec = _gk(f, pr, q2, 0.01) + _gk(f, q2, ps, 0.01)
    else:
        q1, q2 = ray.dist(1000.0), ray.dist(2000.0)
        tec = _gk(f, p0, q1, 0.001) + _gk(f, q1, q2, 0.01) + _gk(f, q2, ps, 0.01)
    return tec * 1000.0 / 1e16        # km·m⁻³ → TECU


def delay_m(ai: Sequence[float], month: int, ut_hours: float, rx: tuple, sat: tuple,
            f_hz: float = F_E1) -> float:
    """Ionospheric group delay [m] on frequency f_hz."""
    return 40.3e16 / f_hz ** 2 * stec(ai, month, ut_hours, rx, sat)


_cache: dict = {}


def delay_for(ai: dict, rx_lla: tuple, sat_lla: tuple, week: int, t_gps: float,
              f_hz: float = F_E1) -> float:
    """Delay [m] for the position model: receiver and satellite as (lat, lon, height [m]),
    time as GPS week and second. The UT is taken from GPS time (leap seconds are
    irrelevant for the model). Cached: 0.01° at the receiver, 0.05° for the satellite,
    30 s in time – the model changes far less over that."""
    from datetime import datetime, timedelta, timezone
    # a solution that went astray (e.g. right after a jump in the sample stream)
    # can bring an absurd time or receiver height: no ionosphere for those
    # (live test: OverflowError from datetime ended a run)
    secs = week * 604800.0 + t_gps
    if not (np.isfinite(secs) and 0.0 <= secs < 1e10 and np.all(np.isfinite(rx_lla))
            and np.all(np.isfinite(sat_lla)) and -1e4 < rx_lla[2] < 1e6):
        return 0.0
    coeff = (float(ai.get("ai0", 0.0)), float(ai.get("ai1", 0.0)), float(ai.get("ai2", 0.0)))
    key = (coeff, round(rx_lla[0], 2), round(rx_lla[1], 2), round(rx_lla[2] / 100.0),
           round(sat_lla[0] / 0.05), round(sat_lla[1] / 0.05), int((week * 604800 + t_gps) // 30))
    tec = _cache.get(key)
    if tec is None:
        t = datetime(1980, 1, 6, tzinfo=timezone.utc) + timedelta(seconds=week * 604800 + t_gps)
        ut = t.hour + t.minute / 60.0 + t.second / 3600.0
        try:
            tec = stec(coeff, t.month, ut, (rx_lla[0], rx_lla[1], max(rx_lla[2], 0.0)),
                       sat_lla)
        except ValueError:
            tec = 0.0
        if len(_cache) > 20000:
            _cache.clear()
        _cache[key] = tec
    return 40.3e16 / f_hz ** 2 * tec
