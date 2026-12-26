"""Stage 4 – Position from pseudoranges.

Pseudorange
-----------
Tracking delivers, for each code period, the sample at which it arrives.
Stage 3 delivers the transmit time (satellite time) of one of these code
periods. Since each code period lasts exactly 1 ms of satellite time, this
tells us for every sample S which satellite time t_SV(S) is being received
(linearly interpolated between two code starts).

At a common reception time (epoch, sample S) the following holds for every
satellite:

    ρ = c · (t_rx − t_SV) = |r_sat − r_rx| + b − c·Δt_SV + I + T

with the unknown receiver clock error b (in metres), the satellite clock
correction Δt_SV (stage 3), the ionospheric delay I (Klobuchar) and the
tropospheric delay T. Unknowns are x, y, z and b – solvable with at least
4 satellites.

Solution
--------
Linearised least squares, iterated (Gauss-Newton), starting at the centre
of the Earth. The satellite position is computed at transmit time and
rotated by the Earth's rotation during the signal travel time (Sagnac
effect, up to ≈30 m).

Accuracy measure DOP
--------------------
(HᵀH)⁻¹ describes how measurement errors propagate into the solution. The
square roots of the diagonal in the local east-north-up frame give HDOP
(horizontal), VDOP (vertical), PDOP (3D), TDOP (clock) and GDOP (all). If
all satellites are on one side of the sky, the DOP becomes large.
"""

from __future__ import annotations

import math
from dataclasses import dataclass, field, replace
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np

from . import geoid
from . import navigation as nav
from .constants import C, CODES_PER_BIT

# WGS-84
WGS_A = 6378137.0
WGS_F = 1 / 298.257223563
WGS_E2 = WGS_F * (2 - WGS_F)

REFERENCE_LOCATOR = "JO31jf"
DEFAULT_LEAP_SECONDS = 18          # GPS − UTC since 2017
BDT_GPS_LEAP_S = 14                # GPS − BDT: leap seconds between 1980 and 2006


def leap_seconds_from(channels) -> Tuple[Optional[int], str]:
    """GPS − UTC [s] from the navigation messages: GPS page 18, else Galileo
    word 6 (GST − UTC = GPS − UTC), else BeiDou B-CNAV1 page 1, D1 subframe 5
    page 10 or B-CNAV2 type 34 (BDT − UTC + 14 s).
    Returns (None, "") if none was received."""
    order = (("gps", "iono_utc", 0, "GPS"), ("galileo", "utc", 0, "Galileo"),
             ("beidou", "utc", BDT_GPS_LEAP_S, "BeiDou"),
             ("b1i", "utc", BDT_GPS_LEAP_S, "BeiDou D1"),
             ("b3i", "utc", BDT_GPS_LEAP_S, "BeiDou D1 (B3I)"),
             ("b2a", "utc", BDT_GPS_LEAP_S, "BeiDou B-CNAV2"),
             ("e5b", "utc", 0, "Galileo E5b"), ("b2b", "utc", BDT_GPS_LEAP_S, "BeiDou B-CNAV3"))
    for system, attr, add, name in order:
        for k in channels:
            if getattr(k, "system", "gps") != system:
                continue
            d = getattr(k, attr, None)
            if d and d.get("dt_ls") is not None:
                return int(d["dt_ls"]) + add, name
    return None, ""


# ---------------------------------------------------------------------------
# Coordinates
# ---------------------------------------------------------------------------
def lla_to_ecef(lat_deg: float, lon_deg: float, height: float = 0.0) -> np.ndarray:
    lat, lon = math.radians(lat_deg), math.radians(lon_deg)
    n = WGS_A / math.sqrt(1 - WGS_E2 * math.sin(lat) ** 2)
    return np.array([(n + height) * math.cos(lat) * math.cos(lon),
                     (n + height) * math.cos(lat) * math.sin(lon),
                     (n * (1 - WGS_E2) + height) * math.sin(lat)])


def ecef_to_lla(x: Sequence[float]) -> Tuple[float, float, float]:
    """ECEF [m] -> (latitude [°], longitude [°], height above ellipsoid [m]), iterative."""
    x, y, z = (float(v) for v in x)
    lon = math.atan2(y, x)
    p = math.hypot(x, y)
    if p < 1e-6:
        return (90.0 if z > 0 else -90.0), math.degrees(lon), abs(z) - WGS_A * (1 - WGS_F)
    lat = math.atan2(z, p * (1 - WGS_E2))
    h = 0.0
    for _ in range(10):
        n = WGS_A / math.sqrt(1 - WGS_E2 * math.sin(lat) ** 2)
        h = p / math.cos(lat) - n
        lat_new = math.atan2(z, p * (1 - WGS_E2 * n / (n + h)))
        if abs(lat_new - lat) < 1e-12:
            lat = lat_new
            break
        lat = lat_new
    return math.degrees(lat), math.degrees(lon), h


def enu_matrix(lat_deg: float, lon_deg: float) -> np.ndarray:
    """Rotation matrix ECEF -> local east-north-up."""
    la, lo = math.radians(lat_deg), math.radians(lon_deg)
    return np.array([[-math.sin(lo), math.cos(lo), 0.0],
                     [-math.sin(la) * math.cos(lo), -math.sin(la) * math.sin(lo), math.cos(la)],
                     [math.cos(la) * math.cos(lo), math.cos(la) * math.sin(lo), math.sin(la)]])


def azimuth_elevation(rx: np.ndarray, sat: np.ndarray) -> Tuple[float, float]:
    """Azimuth and elevation [°] of the satellite as seen from the receiver."""
    lat, lon, _ = ecef_to_lla(rx)
    e, n, u = enu_matrix(lat, lon) @ (sat - rx)
    return math.degrees(math.atan2(e, n)) % 360.0, math.degrees(math.atan2(u, math.hypot(e, n)))


def maidenhead(lat: float, lon: float, digits: int = 6) -> str:
    """QTH locator (4, 6 or 8 characters)."""
    lon = min(max(lon + 180.0, 0.0), 360.0 - 1e-9)
    lat = min(max(lat + 90.0, 0.0), 180.0 - 1e-9)
    s = chr(ord("A") + int(lon // 20)) + chr(ord("A") + int(lat // 10))
    s += str(int(lon % 20 // 2)) + str(int(lat % 10 // 1))
    if digits >= 6:
        s += chr(ord("a") + int(lon % 2 * 12)) + chr(ord("a") + int(lat % 1 * 24))
    if digits >= 8:
        s += str(int(lon % (2 / 24) * 120)) + str(int(lat % (1 / 24) * 240))
    return s


def maidenhead_square(loc: str) -> dict:
    """Centre and bounds of a locator."""
    loc = loc.strip()
    if len(loc) not in (4, 6, 8):
        raise ValueError(f"locator '{loc}' must have 4, 6 or 8 characters")
    lon = (ord(loc[0].upper()) - ord("A")) * 20.0 - 180.0
    lat = (ord(loc[1].upper()) - ord("A")) * 10.0 - 90.0
    lon += int(loc[2]) * 2.0
    lat += int(loc[3]) * 1.0
    dlon, dlat = 2.0, 1.0
    if len(loc) >= 6:
        dlon, dlat = 2.0 / 24, 1.0 / 24
        lon += (ord(loc[4].lower()) - ord("a")) * dlon
        lat += (ord(loc[5].lower()) - ord("a")) * dlat
    if len(loc) == 8:
        dlon, dlat = dlon / 10, dlat / 10
        lon += int(loc[6]) * dlon
        lat += int(loc[7]) * dlat
    return {"lat": lat + dlat / 2, "lon": lon + dlon / 2, "lat_min": lat, "lat_max": lat + dlat,
            "lon_min": lon, "lon_max": lon + dlon}


def distance_m(lat1, lon1, lat2, lon2) -> float:
    """Distance over the Earth's surface (haversine, sphere with mean radius)."""
    r = 6371008.8
    p1, p2 = math.radians(lat1), math.radians(lat2)
    dp, dl = p2 - p1, math.radians(lon2 - lon1)
    a = math.sin(dp / 2) ** 2 + math.cos(p1) * math.cos(p2) * math.sin(dl / 2) ** 2
    return 2 * r * math.asin(math.sqrt(a))


# ---------------------------------------------------------------------------
# Satellite orbit and propagation
# ---------------------------------------------------------------------------
def satellite_position(eph: dict, t: float) -> np.ndarray:
    """ECEF position [m] at GPS transmit time t (second of week), IS-GPS-200 table 20-IV."""
    if eph.get("system") == "sbas":                   # GEO: state vector of type 9
        from .sbas import geo_state
        return geo_state(eph, t)[0]
    if eph.get("system") in ("beidou", "b2a", "b2b"):  # B-CNAV1/2/3, BDT = GPS − 14 s
        from . import bcnav1
        return bcnav1.satellite_position(eph, t - bcnav1.BDT_GPS_S)
    if eph.get("system") in ("b1i", "b3i"):           # D1 (stage 7 step 7, 19), incl. GEO
        from . import d1nav
        return d1nav.satellite_position(eph, t - d1nav.BDT_GPS_S)
    if eph.get("system") in ("glonass", "g2"):        # stages 9, 21: state vector, PZ-90.02
        from . import gnav
        return gnav.satellite_position(eph, t)
    if eph.get("system") in ("l5", "l2c"):            # stages 10, 15: CNAV
        from . import cnav
        return cnav.satellite_position(eph, t)
    if eph.get("system") == "gps_if":                 # stage 16: orbit of the L1 message
        return satellite_position(eph["base"], t)
    a = eph["sqrt_a"] ** 2
    tk = nav._time_diff(t, eph["toe"])
    e = eph["e"]
    ek = nav.eccentric_anomaly(eph, t)
    v = math.atan2(math.sqrt(1 - e * e) * math.sin(ek), math.cos(ek) - e)
    phi = v + eph["omega"]
    s2, c2 = math.sin(2 * phi), math.cos(2 * phi)
    u = phi + eph["cus"] * s2 + eph["cuc"] * c2
    r = a * (1 - e * math.cos(ek)) + eph["crs"] * s2 + eph["crc"] * c2
    i = eph["i0"] + eph["cis"] * s2 + eph["cic"] * c2 + eph["idot"] * tk
    xs, ys = r * math.cos(u), r * math.sin(u)
    om = eph["omega0"] + (eph["omega_dot"] - nav.OMEGA_E) * tk - nav.OMEGA_E * eph["toe"]
    return np.array([xs * math.cos(om) - ys * math.cos(i) * math.sin(om),
                     xs * math.sin(om) + ys * math.cos(i) * math.cos(om),
                     ys * math.sin(i)])


def sagnac(sat: np.ndarray, travel_time: float) -> np.ndarray:
    """Rotate the satellite position into the Earth frame at reception time."""
    th = nav.OMEGA_E * travel_time
    c, s = math.cos(th), math.sin(th)
    return np.array([c * sat[0] + s * sat[1], -s * sat[0] + c * sat[1], sat[2]])


def klobuchar(iono: dict, lat: float, lon: float, az: float, el: float, t_gps: float) -> float:
    """Ionospheric delay on L1 [s] by the Klobuchar model (IS-GPS-200 20.3.3.5.2.5)."""
    e = el / 180.0                                     # semicircles
    psi = 0.0137 / (e + 0.11) - 0.022
    phi_i = lat / 180.0 + psi * math.cos(math.radians(az))
    phi_i = min(max(phi_i, -0.416), 0.416)
    lam_i = lon / 180.0 + psi * math.sin(math.radians(az)) / math.cos(phi_i * math.pi)
    phi_m = phi_i + 0.064 * math.cos((lam_i - 1.617) * math.pi)
    t = (4.32e4 * lam_i + t_gps) % 86400.0
    f = 1.0 + 16.0 * (0.53 - e) ** 3
    amp = sum(iono[f"alpha{n}"] * phi_m ** n for n in range(4))
    per = sum(iono[f"beta{n}"] * phi_m ** n for n in range(4))
    amp, per = max(amp, 0.0), max(per, 72000.0)
    x = 2 * math.pi * (t - 50400.0) / per
    if abs(x) < 1.57:
        return f * (5e-9 + amp * (1 - x * x / 2 + x ** 4 / 24))
    return f * 5e-9


def troposphere(el: float, height: float = 0.0) -> float:
    """Tropospheric delay [m]: 2.47 m at zenith, simple mapping function."""
    h = min(max(height, -500.0), 9000.0)
    return 2.47 * math.exp(-h / 8000.0) / (math.sin(math.radians(max(el, 0.5))) + 0.0121)


# ---------------------------------------------------------------------------
# Measurements from tracking + navigation data
# ---------------------------------------------------------------------------
GAL_ID = 100          # satellite id of Galileo En = GAL_ID + n (GPS: id = PRN)
SBAS_ID = 200         # satellite id of SBAS PRN n = SBAS_ID + n (S121 → 321)
BDS_ID = 400          # satellite id of BeiDou Cn = BDS_ID + n (stage 7)
B1I_ID = 500          # BeiDou Cn on B1I = B1I_ID + n (stage 7 step 7) – another signal
                      # of the same satellite, therefore its own measurement and bias
GLO_ID = 600          # GLONASS FDMA channel k = GLO_ID + k + 8 (stage 9)
GLO_SLOT_ID = 700     # GLONASS orbital slot n (almanac only) = GLO_SLOT_ID + n
L5_ID = 800           # GPS PRN n on L5 = L5_ID + n (stage 10) – own band, own measurement
E5A_ID = 900          # Galileo En on E5a = E5A_ID + n (stage 10), in the L5 band
B2A_ID = 1000         # BeiDou Cn on B2a = B2A_ID + n (stage 10), in the L5 band
E5B_ID = 1100         # Galileo En on E5b = E5B_ID + n (stage 14), in the E5b band
B2B_ID = 1200         # BeiDou Cn on B2b = B2B_ID + n (stage 14), in the E5b band
L2C_ID = 1300         # GPS PRN n on L2C = L2C_ID + n (stage 15) – a band of its own
IF_ID = 1400          # GPS PRN n, ionosphere-free from two bands = IF_ID + n (stage 16)
E6_ID = 1500          # Galileo En on E6 = E6_ID + n (stage 17; HAS only, no measurement)
B3I_ID = 1600         # BeiDou Cn on B3I = B3I_ID + n (stage 19) – a band of its own
G2_ID = 1700         # GLONASS FDMA channel k on G2 = G2_ID + k + 8 (stage 21)
# GNSS whose receiver bias against GPS can be estimated, and the field that holds it
ISB_SYSTEMS = ("galileo", "beidou", "b1i", "glonass", "e5a", "b2a", "e5b", "b2b", "gps_if",
               "b3i", "g2")
ISB_FIELD = {"galileo": "isb_m", "beidou": "isb_bds_m", "b1i": "isb_b1i_m",
             "glonass": "isb_glo_m", "e5a": "isb_e5a_m", "b2a": "isb_b2a_m",
             "e5b": "isb_e5b_m", "b2b": "isb_b2b_m", "gps_if": "isb_if_m", "b3i": "isb_b3i_m",
             "g2": "isb_g2_m"}


def sat_id(system: str, prn: int) -> int:
    return {"galileo": GAL_ID, "sbas": SBAS_ID, "beidou": BDS_ID,
            "b1i": B1I_ID, "glonass": GLO_ID, "l5": L5_ID, "e5a": E5A_ID,
            "b2a": B2A_ID, "e5b": E5B_ID, "b2b": B2B_ID, "l2c": L2C_ID,
            "e6": E6_ID, "b3i": B3I_ID, "g2": G2_ID}.get(system, 0) + prn


def sat_label(i: int) -> str:
    """Readable name of a satellite id: 'E11', 'G05', 'S121', 'C30' or 'R+03'."""
    if i > G2_ID:
        return f"R{i - G2_ID - 8:+03d} G2"
    if i > B3I_ID:
        return f"C{i - B3I_ID:02d} B3I"
    if i > E6_ID:
        return f"E{i - E6_ID:02d} E6"
    if i > IF_ID:
        return f"G{i - IF_ID:02d} IF"
    if i > L2C_ID:
        return f"G{i - L2C_ID:02d} L2C"
    if i > B2B_ID:
        return f"C{i - B2B_ID:02d} B2b"
    if i > E5B_ID:
        return f"E{i - E5B_ID:02d} E5b"
    if i > B2A_ID:
        return f"C{i - B2A_ID:02d} B2a"
    if i > E5A_ID:
        return f"E{i - E5A_ID:02d} E5a"
    if i > L5_ID:
        return f"G{i - L5_ID:02d} L5"
    if i > GLO_SLOT_ID:
        return f"R slot {i - GLO_SLOT_ID}"
    if i > GLO_ID:
        return f"R{i - GLO_ID - 8:+03d}"
    if i > B1I_ID:
        return f"C{i - B1I_ID:02d}i"
    if i > BDS_ID:
        return f"C{i - BDS_ID:02d}"
    if i > SBAS_ID:
        return f"S{i - SBAS_ID}"
    return f"E{i - GAL_ID:02d}" if i > GAL_ID else f"G{i:02d}"


def is_galileo(i: int) -> bool:
    return GAL_ID < i < SBAS_ID


def is_sbas(i: int) -> bool:
    return SBAS_ID < i < BDS_ID


def is_beidou(i: int) -> bool:
    """BeiDou B1C (B1I has its own ids, see is_b1i)."""
    return BDS_ID < i < B1I_ID


def is_b1i(i: int) -> bool:
    return B1I_ID < i < GLO_ID


def is_glonass(i: int) -> bool:
    return GLO_ID < i < L5_ID


def is_l5(i: int) -> bool:
    return L5_ID < i < E5A_ID


def is_e5a(i: int) -> bool:
    return E5A_ID < i < B2A_ID


def is_b2a(i: int) -> bool:
    return B2A_ID < i < E5B_ID


def is_e5b(i: int) -> bool:
    return E5B_ID < i < B2B_ID


def is_b2b(i: int) -> bool:
    return B2B_ID < i < L2C_ID


def is_l2c(i: int) -> bool:
    return L2C_ID < i <= IF_ID


def is_if(i: int) -> bool:
    """Ionosphere-free combination of two bands (stage 16)."""
    return IF_ID < i <= E6_ID


def is_e6(i: int) -> bool:
    return E6_ID < i <= B3I_ID


def is_b3i(i: int) -> bool:
    return B3I_ID < i <= G2_ID


def is_g2(i: int) -> bool:
    """GLONASS L2OF, by frequency channel (stage 21)."""
    return i > G2_ID


def system_of(i: int) -> str:
    if is_g2(i):
        return "g2"
    if is_b3i(i):
        return "b3i"
    if is_e6(i):
        return "e6"
    if is_if(i):
        return "gps_if"
    if is_l2c(i):
        return "l2c"
    if is_b2b(i):
        return "b2b"
    if is_e5b(i):
        return "e5b"
    if is_b2a(i):
        return "b2a"
    if is_e5a(i):
        return "e5a"
    if is_l5(i):
        return "l5"
    if is_glonass(i):
        return "glonass"
    return ("b1i" if is_b1i(i) else "beidou" if is_beidou(i) else "sbas" if is_sbas(i) else
            "galileo" if is_galileo(i) else "gps")


def bgto_s(bgto: Optional[dict], tow: float) -> float:
    """BDT − GPS time [s] beyond the 14 s, from the broadcast BGTO; 0 if unknown."""
    if not bgto:
        return 0.0
    dt = nav._time_diff(tow, bgto["t0"])
    return bgto["a0"] + bgto["a1"] * dt + bgto["a2"] * dt * dt


def carrier_hz(sat: int) -> float:
    if is_l2c(sat):
        from .l2c import F_L2
        return F_L2
    if is_e5b(sat) or is_b2b(sat):
        from .e5b import F_E5B
        return F_E5B
    if is_l5(sat) or is_e5a(sat) or is_b2a(sat):
        from .l5 import F_L5
        return F_L5
    if is_glonass(sat):
        from .glonass import carrier
        return carrier(sat - GLO_ID)
    if is_b1i(sat):
        from .b1i import F_CARRIER
        return F_CARRIER
    if is_g2(sat):
        from .g2 import carrier
        return carrier(sat - G2_ID)
    if is_b3i(sat):
        from .b3i import F_B3I
        return F_B3I
    from .constants import F_L1
    return F_L1


def ggto_s(ggto: Optional[dict], tow: float) -> float:
    """GST − GPS time [s] from the broadcast GGTO (word 10); 0 if unknown."""
    if not ggto:
        return 0.0
    return ggto["a0g"] + ggto["a1g"] * nav._time_diff(tow, ggto["t0g"])


@dataclass
class Channel:
    """Everything needed for the pseudorange of one satellite."""
    prn: int
    eph: dict
    sample: np.ndarray            # start of each code period [sample]
    valid: np.ndarray             # code period usable
    k_mark: int                   # code period with known transmit time
    tow_mark: float               # its satellite time [s of week]
    f_carrier: Optional[np.ndarray] = None   # measured carrier frequency [Hz] per code period
    carrier_phase: Optional[np.ndarray] = None   # accumulated carrier NCO phase [cycles]
    cn0: Optional[np.ndarray] = None             # C/N0 estimate [dB-Hz] per code period
    period_s: float = 0.001                      # code period (Galileo E1: 4 ms)
    device: int = 0                              # receiving HackRF (stage 16: 1 = second one)

    @property
    def system(self) -> str:
        return system_of(self.prn)

    @property
    def carrier_hz(self) -> float:
        """Carrier frequency of the signal (B1I: 1561.098 MHz, all others L1)."""
        return carrier_hz(self.prn)

    @property
    def wavelength(self) -> float:
        return C / self.carrier_hz

    def cn0_at(self, s: float) -> Optional[float]:
        """C/N0 [dB-Hz] at sample s (None if unknown).

        The estimate comes in blocks of 0.2–0.4 s and the newest one is still empty
        (live, Galileo: at about every third epoch). Then the last value of the second
        before counts. Without any there the estimate found no signal: 20 dB-Hz.
        Unknown would be weighted like a strong signal."""
        if self.cn0 is None:
            return None
        k = min(max(int(np.searchsorted(self.sample, s)), 0), len(self.sample) - 1)
        v = float(self.cn0[k])
        if np.isfinite(v):
            return v
        before = self.cn0[max(0, k - int(round(1.0 / self.period_s))):k]
        good = before[np.isfinite(before)]
        if good.size:
            return float(good[-1])
        return 20.0 if np.isfinite(self.cn0).any() else None

    def t_sv(self, s: float) -> Optional[float]:
        """Satellite time received at sample s (None outside / invalid)."""
        k = int(np.searchsorted(self.sample, s, side="right")) - 1
        if k < 0 or k >= len(self.sample) - 1 or not (self.valid[k] and self.valid[k + 1]):
            return None
        frac = (s - self.sample[k]) / (self.sample[k + 1] - self.sample[k])
        return self.tow_mark + self.period_s * (k - self.k_mark + frac)

    def phase(self, s: float) -> Optional[float]:
        """Accumulated carrier phase [cycles] at sample s (None outside / invalid)."""
        if self.carrier_phase is None:
            return None
        k = int(np.searchsorted(self.sample, s, side="right")) - 1
        if k < 0 or k >= len(self.sample) - 1 or not (self.valid[k] and self.valid[k + 1]):
            return None
        frac = (s - self.sample[k]) / (self.sample[k + 1] - self.sample[k])
        return float(self.carrier_phase[k] + frac * (self.carrier_phase[k + 1]
                                                     - self.carrier_phase[k]))

    def doppler(self, s: float, fs: float, half_s: float = 0.05) -> Optional[float]:
        """Measured carrier frequency [Hz] around sample s.

        Preferably from the carrier phase difference over ±half_s (integrated
        Doppler, much less noisy than the NCO frequency), otherwise the mean
        NCO frequency.
        """
        h = half_s * fs
        p1, p2 = self.phase(s - h), self.phase(s + h)
        if p1 is not None and p2 is not None:
            return (p2 - p1) / (2 * half_s)
        if self.f_carrier is None:
            return None
        i = int(np.searchsorted(self.sample, s))
        n = max(1, int(half_s / self.period_s))
        if not n <= i < len(self.sample) - n or not self.valid[i - n:i + n].all():
            return None
        return float(np.mean(self.f_carrier[i - n:i + n]))


def glonass_channel_bias(solutions: Sequence["Solution"]) -> Optional[dict]:
    """Inter-channel bias of GLONASS (FDMA): the signals pass the receiver's
    filters at different frequencies, so their group delays differ. Mean
    residual per frequency channel over all epochs, and a straight line over
    the channel number k (the HackRF baseband filter is smooth across the
    band). Only a diagnosis – the filter would take a constant part into its
    clock and a part into the position; the line needs ≥ 3 channels."""
    per: Dict[int, List[float]] = {}
    # G1, or G2 (stage 21) if there is no G1: other filters, so the bands are not mixed
    on_l1 = any(is_glonass(sid) for l in solutions for sid in l.residuals)
    mine, first = (is_glonass, GLO_ID) if on_l1 else (is_g2, G2_ID)
    for l in solutions:
        for sid, r in l.residuals.items():
            if mine(sid) and r is not None and math.isfinite(r):
                per.setdefault(sid - first - 8, []).append(float(r))
    if not per:
        return None
    ks = sorted(per)
    mean = {k: float(np.mean(per[k])) for k in ks}
    out = {"channels": {f"{k:+d}": round(mean[k], 2) for k in ks}}
    if len(ks) >= 3:
        slope, icpt = np.polyfit(ks, [mean[k] for k in ks], 1)
        out["slope_m_per_channel"] = round(float(slope), 3)
        out["spread_m"] = round(float(np.std([mean[k] - (slope * k + icpt) for k in ks])), 2)
    return out


def channels_from(tracks: Sequence, nav_channels: Sequence,
                  settle_s: float = 0.5) -> Tuple[List[Channel], List[str]]:
    """Joins tracks with time mark and ephemeris. Returns (channels, notes).

    GPS and Galileo may be mixed (stage 6B). Galileo satellites get the id
    GAL_ID + PRN; their satellite time (GST) is moved to GPS time with the
    broadcast GGTO, so that all channels count in one time scale.
    """
    out, notes = [], []
    nk = {(getattr(k, "system", "gps"), k.prn): k for k in nav_channels}
    ggto = next((k.ggto for k in nav_channels if getattr(k, "ggto", None)), None)
    # E5a and E1 broadcast the same GGTO (F/NAV page 4 and I/NAV word 10)
    bgto = next((k.bgto[1] for k in nav_channels if 1 in (getattr(k, "bgto", None) or {})), None)
    tau_gps = next((k.tau_gps for k in nav_channels if getattr(k, "system", "") in ("glonass", "g2")
                    and getattr(k, "tau_gps", None) is not None), None)
    if any(getattr(k, "system", "gps") in ("galileo", "e5a", "e5b") for k in nav_channels) \
            and ggto is None:
        notes.append("no GPS–Galileo time offset received (I/NAV word 10, F/NAV page 4) "
                     "– GGTO set to 0")
    if any(getattr(k, "system", "gps") == "b2a" for k in nav_channels) and bgto is None:
        notes.append("B2a: no GPS–BeiDou time offset (B-CNAV2 type 33) – set to 0; "
                     "the GPS–B2a bias takes it up")
    if any(getattr(k, "system", "gps") == "b2b" for k in nav_channels) and bgto is None:
        notes.append("B2b: no GPS–BeiDou time offset (B-CNAV3 type 40) – set to 0; "
                     "the E5b–B2b bias takes it up")
    if any(getattr(k, "system", "gps") == "b1i" for k in nav_channels) and bgto is None:
        notes.append("B1I: no GPS–BeiDou time offset (BGTO comes from B1C) – set to 0; "
                     "the GPS–B1I bias takes it up")
    if any(getattr(k, "system", "gps") == "b3i" for k in nav_channels) and bgto is None:
        notes.append("B3I: no GPS–BeiDou time offset (BGTO comes from B1C/B2a/B2b) – set "
                     "to 0; the GPS–B3I bias takes it up")
    for tr in tracks:
        system = getattr(tr, "system", "gps")
        k = nk.get((system, tr.prn))
        if k is None:
            continue
        sid = sat_id(system, tr.prn)
        tm = k.time_mark()
        if k.ephemeris is None or tm is None:
            notes.append(f"{sat_label(sid)}: " + ("no time mark" if tm is None
                                                   else "no complete ephemeris"))
            continue
        if k.ephemeris.get("health", 0) != 0:
            notes.append(f"{sat_label(sid)}: satellite flagged unhealthy – not used")
            continue
        d = tr.data
        smp = d["sample"].astype(np.float64)
        ok = smp >= settle_s * tr.fs
        cn0 = d.get("cn0")
        if cn0 is not None:
            ok &= ~np.isnan(cn0) | (smp < (settle_s + 0.3) * tr.fs)
        tow = tm["tow_s"]
        period_s = 0.001
        if system == "galileo":
            tow -= ggto_s(ggto, tow)
            period_s = 0.004
        elif system in ("e5a", "e5b"):               # GST, 1-ms code periods
            tow -= ggto_s(ggto, tow)
        elif system == "beidou":                     # time mark already + 14 s
            tow -= bgto_s(bgto, tow)
            period_s = 0.010
        elif system in ("b2a", "b2b"):               # B-CNAV2/3: + 14 s, 1-ms code periods
            tow -= bgto_s(bgto, tow)
        elif system in ("glonass", "g2"):            # T_GPS − T_GL = ΔT + τGPS (ICD 4.5):
            tow += tau_gps or 0.0                    # the fraction τGPS (a few ns)
        elif system in ("b1i", "b3i"):               # D1: time mark already + 14 s; the
            tow -= bgto_s(bgto, tow)                 # offset comes from B1C (A0GPS of D1
                                                     # is "not broadcast temporarily")
        eph = k.ephemeris if "prn" in k.ephemeris else dict(k.ephemeris, prn=k.prn)
        out.append(Channel(sid, eph, smp, ok, tm["period"], tow,
                           d.get("f_carrier"), d.get("carrier_phase"), d.get("cn0"), period_s))
    return out, notes


# ---------------------------------------------------------------------------
# Solution
# ---------------------------------------------------------------------------
@dataclass
class Solution:
    t_rx: float                        # receiver time of the epoch (with clock error) [s of week]
    sample: float
    ecef: np.ndarray
    clock_m: float                     # receiver clock error × c [m]
    sats: List[int]
    residuals: Dict[int, float]        # measured − computed [m]
    az_el: Dict[int, Tuple[float, float]]
    dop: Dict[str, float]
    rejected: Dict[int, str] = field(default_factory=dict)
    iterations: int = 0
    velocity: Optional[np.ndarray] = None   # receiver velocity ECEF [m/s] (stage 6C)
    drift_mps: Optional[float] = None       # receiver clock drift × c [m/s] (stage 6C)
    kind: str = "ls"                        # "ls" single epoch, "ekf" Kalman filter
    smoothed: bool = False                  # carrier-smoothed pseudoranges used
    isb_m: Optional[float] = None           # estimated GPS–Galileo inter-system bias × c [m]
    isb_bds_m: Optional[float] = None       # estimated GPS–BeiDou inter-system bias × c [m]
    isb_b1i_m: Optional[float] = None       # estimated GPS–BeiDou B1I bias × c [m]
    isb_e5a_m: Optional[float] = None       # estimated GPS L5–Galileo E5a bias × c [m]
    isb_b2a_m: Optional[float] = None       # estimated GPS L5–BeiDou B2a bias × c [m]
    isb_e5b_m: Optional[float] = None       # estimated bias of Galileo E5b × c [m]
    isb_b2b_m: Optional[float] = None       # estimated Galileo E5b–BeiDou B2b bias × c [m]
    isb_b3i_m: Optional[float] = None       # stage 19: estimated bias of BeiDou B3I × c [m]
    isb_g2_m: Optional[float] = None        # stage 21: estimated bias of GLONASS G2 × c [m]
    dev_m: Optional[float] = None           # stage 16: remaining offset of the second HackRF [m]
    isb_if_m: Optional[float] = None        # stage 16: bias of the ionosphere-free rows [m]
    integrity: Optional[dict] = None        # stage 6D: EGNOS protection levels (HPL/VPL)

    @property
    def velocity_enu(self) -> Optional[np.ndarray]:
        if self.velocity is None:
            return None
        lat, lon, _ = self.lla
        return enu_matrix(lat, lon) @ self.velocity

    @property
    def speed(self) -> Optional[float]:
        v = self.velocity_enu
        return None if v is None else float(np.hypot(v[0], v[1]))

    @property
    def t_gps(self) -> float:
        return self.t_rx - self.clock_m / C

    @property
    def lla(self) -> Tuple[float, float, float]:
        return ecef_to_lla(self.ecef)

    @property
    def rms(self) -> float:
        r = np.array(list(self.residuals.values()))
        return float(np.sqrt(np.mean(r ** 2))) if r.size else float("nan")


@dataclass
class Corrections:
    ionosphere: bool = True
    troposphere: bool = True
    sagnac: bool = True
    clock: bool = True
    iono_params: Optional[dict] = None        # None -> default values
    isb: str = "auto"         # GPS–Galileo and GPS–BeiDou bias: "estimate", "auto" (estimate
                              # with ≥ 2 satellites of the system and ≥ 2 others, one
                              # measurement more than unknowns), "fixed" (use isb_m, isb_bds_m)
    isb_m: float = 0.0        # bias added to Galileo pseudoranges when not estimated [m]
    isb_bds_m: float = 0.0    # bias added to BeiDou pseudoranges when not estimated [m]
    isb_b1i_m: float = 0.0    # bias added to BeiDou B1I pseudoranges when not estimated [m]
    isb_glo_m: float = 0.0    # bias added to GLONASS pseudoranges when not estimated [m]
    isb_e5a_m: float = 0.0    # bias added to Galileo E5a pseudoranges when not estimated [m]
    isb_b2a_m: float = 0.0    # bias added to BeiDou B2a pseudoranges when not estimated [m]
    isb_e5b_m: float = 0.0    # bias added to Galileo E5b pseudoranges when not estimated [m]
    isb_b2b_m: float = 0.0    # bias added to BeiDou B2b pseudoranges when not estimated [m]
    isb_if_m: float = 0.0     # stage 16: bias of the ionosphere-free GPS pseudoranges [m]
    isb_b3i_m: float = 0.0    # stage 19: bias added to BeiDou B3I pseudoranges [m]
    isb_g2_m: float = 0.0     # stage 21: bias added to GLONASS G2 pseudoranges [m]
    bdgim: Optional[dict] = None              # stage 7: BDGIM α1–α9 (BeiDou ionosphere)
    b1i_iono: Optional[dict] = None           # stage 7 step 7: BeiDou Klobuchar (D1)
    nequick: Optional[dict] = None            # Galileo ai0, ai1, ai2 for NeQuick G (all systems)
    sbas: Optional[object] = None             # stage 6D: sbas.Corrections (state) or None
    sbas_messages: Optional[list] = None      # stage 6D: decoded SBAS messages (with sample)
    bds_d2: Optional[object] = None           # d2nav.D2Corrections (BeiDou GEO, beta) or None
    has: Optional[object] = None              # stage 17: has.HasCorrections (Galileo HAS) or None
    ppp: Optional[object] = None              # stage 18: pppb2b.PppCorrections (BeiDou PPP-B2b)


@dataclass
class SatModel:
    """Geometry and modelled pseudorange (without receiver clock) of one satellite."""
    sat: np.ndarray            # position at transmit time, rotated into the ECEF frame at reception
    u: np.ndarray              # unit vector receiver -> satellite
    range: float               # geometric distance [m]
    model: float               # range − c·Δt_SV + atmosphere [m]
    dtsv: float                # satellite clock correction [s]
    t_tx: float                # transmit time (GPS) [s of week]
    travel: float              # signal travel time [s]
    az: float = 0.0
    el: float = 90.0


def sat_model(eph: dict, tsv: float, x: np.ndarray, corr: "Corrections", iono: dict,
              lla: Optional[Tuple[float, float, float]] = None,
              sat_number: Optional[int] = None) -> SatModel:
    """Measurement model of one satellite for a receiver at x.

    sat_number: GNSS-Lab's satellite number (sat_id), for corrections per satellite (HAS).
    lla = (lat, lon, height) of x enables elevation-dependent corrections;
    without it (start of the iteration far from the Earth's surface) the
    travel time is assumed to be 75 ms and the atmosphere is left out.
    """
    dtsv = nav.clock_correction(eph, tsv) if corr.clock else 0.0
    fast = 0.0
    sb = None
    if corr.sbas is not None and eph.get("system", "gps") in ("gps", "sbas"):
        sb = corr.sbas.for_sat(eph.get("prn"), tsv, eph.get("iode"))
        if sb is not None:
            dtsv += sb["dclock"]
            fast = sb["prc"]
    hs = None
    if corr.has is not None and corr.clock and eph.get("system", "gps") in ("gps", "galileo", "e5b"):
        system = eph.get("system", "gps")
        num = sat_number - sat_id(system, 0) if sat_number is not None else \
            eph.get("prn", eph.get("svid"))
        hs = corr.has.for_sat(system, num,
                              eph.get("iode") if system == "gps" else eph.get("iodnav"), tsv)
        if hs is not None:
            # HAS (ICD 7.3/7.4): broadcast clock polynomial without T_GD/BGD and without
            # the Kepler term; relativity from x·v; the code bias replaces T_GD/BGD
            dtsv = nav.clock_correction(eph, tsv, with_tgd=False) - nav.F_REL * eph["e"] \
                * eph["sqrt_a"] * math.sin(nav.eccentric_anomaly(eph, tsv))
    pb = None
    if corr.ppp is not None and hs is None and corr.clock and \
            eph.get("system", "gps") in ("gps", "beidou", "galileo", "e5b"):
        system = eph.get("system", "gps")
        num = sat_number - sat_id(system, 0) if sat_number is not None else \
            eph.get("prn", eph.get("svid"))
        pb = corr.ppp.for_sat(system, num, eph, tsv)
        if pb is not None and pb["dcb_m"] is not None:
            # PPP-B2b (ICD 7.3): the code bias of the signal replaces the group delay
            dtsv = nav.clock_correction(eph, tsv, with_tgd=False)
    t_tx = tsv - dtsv
    sat = satellite_position(eph, t_tx)
    if pb is not None:
        # ICD 7.4/7.5: X = X_broadcast − δX, t = t_broadcast − C0/c, l̃ = l − DCB
        from .pppb2b import rac_to_ecef
        vel = satellite_position(eph, t_tx + 0.5) - satellite_position(eph, t_tx - 0.5)
        sat = sat - rac_to_ecef(sat, vel, pb["rac"])
        dtsv -= pb["c0_m"] / C
        if pb["dcb_m"] is not None:
            fast -= pb["dcb_m"]                 # corrected pseudorange = measured − DCB
        fast += corr.ppp.datum.get(system, 0.0)  # without the common part of the system
    if hs is not None:
        from .has import ntw_to_ecef
        vel = satellite_position(eph, t_tx + 0.5) - satellite_position(eph, t_tx - 0.5)
        dtsv += -2.0 * float(sat @ vel) / C ** 2 + hs["dclock_m"] / C
        sat = sat + ntw_to_ecef(sat, vel, hs["ntw"])
        fast += hs["code_bias_m"]               # corrected pseudorange = measured + CB
        fast += corr.has.datum.get(system, 0.0)  # without the common part of the system
    if sb is not None:
        sat = sat + np.asarray(sb["dpos"])
    if corr.bds_d2 is not None and eph.get("system") == "b1i":
        d2 = corr.bds_d2.for_sat(eph.get("prn"), tsv)     # BeiDou D2 Δt (beta)
        if d2 is not None:
            fast += d2["dt_m"]                  # corrected pseudorange = measured + Δt
    travel = np.linalg.norm(sat - x) / C if lla is not None else 0.075
    if corr.sagnac:
        sat = sagnac(sat, travel)
    d = sat - x
    r = float(np.linalg.norm(d))
    delay, az, el = 0.0, 0.0, 90.0
    if lla is not None:
        az, el = azimuth_elevation(x, sat)
        if corr.troposphere:
            delay += troposphere(el, lla[2])
        if corr.ionosphere and eph.get("system") != "gps_if":   # stage 16: free of it
            g = None
            if corr.sbas is not None:           # EGNOS grid where it covers the pierce point
                g = corr.sbas.iono(lla[0], lla[1], az, el, tsv)
            system = eph.get("system")
            f_sig = carrier_hz(sat_id(system or "gps", eph.get("prn", 1)
                                      if system in ("glonass", "g2") else 1))
            g2 = None
            if g is None and corr.bds_d2 is not None:     # BeiDou D2 grid (beta, on B1I)
                g2 = corr.bds_d2.iono(lla[0], lla[1], az, el, tsv)
            if g is not None:
                delay += g[0] * (1575.42e6 / f_sig) ** 2
            elif g2 is not None:
                delay += g2[0] * (1561.098e6 / f_sig) ** 2
            elif corr.bdgim and system in ("beidou", "b1i", "b2a", "b2b", "b3i"):
                # BeiDou: its own model (BDGIM), scaled to the carrier of the signal
                from .bdgim import delay as bdgim_delay, mjd_from_gps
                week = eph.get("week") or 0
                delay += bdgim_delay(corr.bdgim, lla[0], lla[1], az, el,
                                     mjd_from_gps(week, t_tx + travel), f_sig)
            elif corr.nequick and (system in ("galileo", "e5a", "e5b") or eph.get("week")):
                # NeQuick G for every signal once Galileo's coefficients are there: over
                # Europe Klobuchar is 1.1 m too long on L1, at night most of all
                # (docs/stage6_galileo.md), which pushed the height down
                from .nequick import delay_for
                delay += delay_for(corr.nequick, lla, ecef_to_lla(sat),
                                   eph.get("week") or 0, t_tx + travel, f_sig)
            elif corr.b1i_iono and system in ("b1i", "b3i"):
                # BeiDou Klobuchar (D1): the delay on B1I, scaled to the carrier
                from .d1nav import BDT_GPS_S, klobuchar as bds_klobuchar
                delay += C * bds_klobuchar(corr.b1i_iono, lla[0], lla[1], az, el,
                                           (t_tx + travel - BDT_GPS_S) % 604800) \
                    * (1561.098e6 / f_sig) ** 2
            else:
                delay += C * klobuchar(iono, lla[0], lla[1], az, el, (t_tx + travel) % 86400) \
                    * (1575.42e6 / f_sig) ** 2
    system = eph.get("system")
    if system in ISB_FIELD:
        delay += getattr(corr, ISB_FIELD[system])
    # SBAS fast correction: corrected pseudorange = measured + PRC
    return SatModel(sat, d / r, r, r - C * dtsv + delay - fast, dtsv, t_tx, travel, az, el)


def has_datum(corr: Corrections, meas, ephs: Dict[int, dict]) -> None:
    """Stage 17: the common part of the HAS corrections per system of this epoch
    (has.HasCorrections.set_datum). meas: [(sat number, satellite time)]."""
    if corr.has is None and corr.ppp is None:
        return
    sats = []
    for prn, tsv in meas:
        eph = ephs.get(prn)
        if eph is not None:
            system = eph.get("system", "gps")
            sats.append((system, prn - sat_id(system, 0), eph, tsv))
    for store in (corr.has, corr.ppp):
        if store is not None:
            store.set_datum(sats)


def _least_squares(meas: List[Tuple[int, float]], ephs: Dict[int, dict], t_rx: float,
                   corr: Corrections, max_iter: int = 15,
                   est: Sequence[str] = (), device: Sequence[int] = (),
                   weights: Optional[Dict[int, float]] = None):
    """Gauss-Newton solution. Returns (x, b, biases, H, residuals, az_el, iterations).

    Unknowns: position, receiver clock b and, for every system in `est`
    (galileo, beidou, b1i), the bias of its pseudoranges against the clock
    (one more column each, 1 for the rows of that system). biases: system →
    value [m] for the estimated systems.

    device (stage 16): satellites received by a second HackRF; they get one more
    column, the clock of that device against the first ("device" in biases).

    weights: 1/sigma per satellite (any common factor); None = all alike.
    """
    x = np.zeros(3)
    b = 0.0
    est = [e for e in ISB_SYSTEMS if e in est]
    if est:
        corr = replace(corr, **{ISB_FIELD[e]: 0.0 for e in est})
    col = {e: 4 + i for i, e in enumerate(est)}
    bias = {e: 0.0 for e in est}
    dev = set(device)
    if dev:
        col["device"] = 4 + len(est)
        bias["device"] = 0.0
    iono = corr.iono_params or nav.EXAMPLE_IONO_UTC
    has_datum(corr, meas, ephs)
    n = len(meas)
    w = np.array([1.0 if weights is None else weights[p] for p, _ in meas])
    cols = 4 + len(est) + (1 if dev else 0)
    for it in range(1, max_iter + 1):
        h = np.zeros((n, cols))
        dz = np.zeros(n)
        az_el = {}
        near = np.linalg.norm(x) > 6.0e6
        lat = lon = height = 0.0
        if near:
            lat, lon, height = ecef_to_lla(x)
        for j, (prn, tsv) in enumerate(meas):
            g = sat_model(ephs[prn], tsv, x, corr, iono, (lat, lon, height) if near else None,
                          sat_number=prn)
            if near:
                az_el[prn] = (g.az, g.el)
            sy = system_of(prn)
            dz[j] = C * (t_rx - tsv) - (g.model + b + bias.get(sy, 0.0)
                                        + (bias["device"] if prn in dev else 0.0))
            h[j, :3] = -g.u
            h[j, 3] = 1.0
            if sy in col:
                h[j, col[sy]] = 1.0
            if prn in dev:
                h[j, col["device"]] = 1.0
        dx, *_ = np.linalg.lstsq(h * w[:, None], dz * w, rcond=None)
        x = x + dx[:3]
        b += dx[3]
        for e, c in col.items():
            bias[e] += dx[c]
        if np.linalg.norm(dx) < 1e-4 and near:
            break
    # residuals after the last step
    res = dz - h @ dx
    return x, b, bias, h, {p: float(v) for (p, _), v in zip(meas, res)}, az_el, it


def _estimate_isb(meas: List[Tuple[int, float]], corr: Corrections) -> Tuple[bool, ...]:
    """Which inter-system biases to estimate: (Galileo, BeiDou B1C, BeiDou B1I).

    Each is an unknown of its own; "auto" needs ≥ 2 satellites of the system,
    ≥ 2 others and one measurement more than unknowns. If there are too few,
    biases are given up in the order B1I, B1C, Galileo. At least one system
    must stay without a bias: it is the reference of the clock (normally
    GPS; without GPS the system with the most satellites)."""
    n = len(meas)
    cnt = {e: sum(system_of(p) == e for p, _ in meas) for e in ISB_SYSTEMS}
    if corr.isb == "estimate":
        use = {e: cnt[e] >= 1 and n - cnt[e] >= 1 for e in ISB_SYSTEMS}
    elif corr.isb == "auto":
        use = {e: cnt[e] >= 2 and n - cnt[e] >= 2 for e in ISB_SYSTEMS}
        for e in ("gps_if", "g2", "b3i", "b2b", "e5b", "b2a", "e5a", "b1i", "beidou", "galileo"):
            if n < 5 + sum(use.values()):
                use[e] = False
    else:
        return tuple(False for _ in ISB_SYSTEMS)
    if n == sum(cnt[e] for e in ISB_SYSTEMS if use[e]):      # no reference rows left
        ref = max((e for e in ISB_SYSTEMS if use[e]), key=lambda e: cnt[e])
        use[ref] = False
    return tuple(use[e] for e in ISB_SYSTEMS)


def _dop(h: np.ndarray, x: np.ndarray) -> Dict[str, float]:
    try:
        q = np.linalg.inv(h.T @ h)
    except np.linalg.LinAlgError:
        return {k: float("inf") for k in ("gdop", "pdop", "hdop", "vdop", "tdop")}
    lat, lon, _ = ecef_to_lla(x)
    r = enu_matrix(lat, lon)
    qe = r @ q[:3, :3] @ r.T
    return {"gdop": float(np.sqrt(np.trace(q))), "pdop": float(np.sqrt(np.trace(q[:3, :3]))),
            "hdop": float(np.sqrt(qe[0, 0] + qe[1, 1])), "vdop": float(np.sqrt(qe[2, 2])),
            "tdop": float(np.sqrt(q[3, 3]))}


def solve(meas: List[Tuple[int, float]], ephs: Dict[int, dict], t_rx: float,
          corr: Optional[Corrections] = None, mask_deg: float = 5.0,
          sample: float = 0.0, max_residual: float = 300.0,
          device: Sequence[int] = ()) -> Optional[Solution]:
    """Position at one epoch from (PRN, satellite time) pairs.

    Satellites below the elevation mask are rejected; with more than four
    satellites one gross outlier (residual > max_residual) is removed.

    device (stage 16): satellites of a second HackRF, already tied to the time of
    the first. What remains of the tie is estimated as one more unknown (dev_m)
    if at least two of them, one other and one measurement more are there.
    """
    corr = corr or Corrections()
    rejected: Dict[int, str] = {}
    meas = list(meas)
    for _ in range(len(meas)):
        est = [e for e, u in zip(ISB_SYSTEMS, _estimate_isb(meas, corr)) if u]
        need = 4 + len(est)
        dev = [p for p, _ in meas if p in set(device)]
        if len(dev) >= 2 and len(meas) - len(dev) >= 1 and len(meas) >= need + 2:
            need += 1
        else:
            dev = []
        if len(meas) < need:
            return None
        x, b, bias, h, res, az_el, it = _least_squares(meas, ephs, t_rx, corr, est=est,
                                                       device=dev)
        if np.linalg.norm(x) < 6.0e6 or np.linalg.norm(x) > 7.0e6:
            return None                                  # not on Earth
        low = [p for p, _ in meas if az_el.get(p, (0, 90))[1] < mask_deg]
        if low and len(meas) - len(low) >= need:
            for p in low:
                rejected[p] = f"elevation {az_el[p][1]:.1f}° below mask"
            meas = [m for m in meas if m[0] not in low]
            continue
        worst = max(res, key=lambda p: abs(res[p]))
        if abs(res[worst]) > max_residual and len(meas) > need:
            rejected[worst] = f"residual {res[worst]:+.0f} m"
            meas = [m for m in meas if m[0] != worst]
            continue
        return Solution(t_rx=t_rx, sample=sample, ecef=x, clock_m=b, sats=[p for p, _ in meas],
                        residuals=res, az_el=az_el, dop=_dop(h, x), rejected=rejected,
                        iterations=it, isb_m=bias.get("galileo"),
                        isb_bds_m=bias.get("beidou"), isb_b1i_m=bias.get("b1i"),
                        isb_e5a_m=bias.get("e5a"), isb_b2a_m=bias.get("b2a"),
                        isb_e5b_m=bias.get("e5b"), isb_b2b_m=bias.get("b2b"),
                        dev_m=bias.get("device"), isb_if_m=bias.get("gps_if"),
                        isb_b3i_m=bias.get("b3i"), isb_g2_m=bias.get("g2"))
    return None


def positions(channels: Sequence[Channel], fs: float, interval: float = 1.0,
              corr: Optional[Corrections] = None, mask_deg: float = 5.0,
              estimator=None) -> List[Solution]:
    """Solutions on a fixed time grid over the common measurement period.

    A satellite tracked for less than half as long as the longest one does not
    limit the period (as long as four others remain); it counts while it is there.

    estimator: an estimation.Estimator (stage 6C: velocity, carrier smoothing,
    Kalman filter); None = single-epoch least squares as in stage 4.
    """
    if len(channels) < 4:
        return []
    spans = [(k.sample[np.argmax(k.valid)], k.sample[-2]) for k in channels]
    longest = max(b - a for a, b in spans)
    full = [x for x in spans if x[1] - x[0] >= 0.5 * longest]
    if len(full) < 4:
        full = spans
    begin, end = max(a for a, _ in full), min(b for _, b in full)
    ephs = {k.prn: k.eph for k in channels}
    out: List[Solution] = []
    t0 = None
    sbas_state, sbas_msgs, sbas_next = None, [], 0
    if corr is not None and corr.sbas_messages:
        from .sbas import Corrections as SbasCorrections
        sbas_state = corr.sbas if corr.sbas is not None else SbasCorrections()
        sbas_msgs = sorted(corr.sbas_messages, key=lambda m: m.sample)
        corr = replace(corr, sbas=sbas_state)
    s = begin
    while s <= end:
        meas = [(k.prn, t) for k in channels if (t := k.t_sv(s)) is not None]
        bridge = estimator is not None and len(meas) >= estimator.par.bridge_sats \
            and estimator.can_bridge(s)
        if len(meas) >= 4 or bridge:
            if t0 is None:
                # set the receiver clock arbitrarily: ≈ 70 ms after the earliest transmit time
                t0 = max(t for _, t in meas) + 0.070 - s / fs
            if sbas_state is not None:          # SBAS messages received up to this epoch
                while sbas_next < len(sbas_msgs) and sbas_msgs[sbas_next].sample <= s:
                    m = sbas_msgs[sbas_next]
                    sbas_state.add(m, t0 + m.sample / fs)
                    sbas_next += 1
            if estimator is None:
                sol = solve(meas, ephs, t0 + s / fs, corr, mask_deg, sample=s,
                            device=[k.prn for k in channels if k.device])
            else:
                sol, _ = estimator.epoch(channels, s, t0 + s / fs, corr, mask_deg)
            if sol is not None:
                if sbas_state is not None:
                    from .sbas import protection_for_solution
                    sol.integrity = protection_for_solution(
                        sol, sbas_state, channels, corr.iono_params or nav.EXAMPLE_IONO_UTC, s)
                out.append(sol)
        s += interval * fs
    return out


def _carrier_wander(k: Channel, i: int) -> float:
    """How much the carrier frequency of a channel wanders [Hz]: spread of the
    medians of five blocks in the second around index i (0 if too short)."""
    n = max(int(0.2 / k.period_s), 1)
    end = min(i + n // 2, len(k.f_carrier))
    if end < 5 * n:
        return 0.0
    return float(np.ptp(np.median(np.reshape(k.f_carrier[end - 5 * n:end], (5, n)), axis=1)))


def doppler_check(channels: Sequence[Channel], solution: Solution,
                  max_wander_hz: float = 20.0) -> Optional[dict]:
    """Independent check via the carrier: orbit Doppler versus measured Doppler.

    With a known position, every satellite's Doppler follows from its orbit.
    The measured carrier frequency deviates from it by −ε·f_L1 (crystal error
    ε of the receiver, common to all satellites). If the ε derived from this
    agrees with the clock drift from the pseudoranges, position, orbits and
    measurements are consistent.

    If the solution carries a receiver velocity (stage 6C), the receiver's own
    motion is included; the spread then shows how well the Dopplers agree with
    one common velocity (meaningful with ≥ 5 satellites).

    A satellite whose carrier wanders by more than max_wander_hz within a second
    is left out ("unsteady"): its loop has slipped, the frequency is no
    measurement. Real recording (L2C, 20 December 2026): satellites in lock
    wander by 2 Hz at most, down to 23 dB-Hz; one that slips, by 50 Hz and more.
    """
    from .constants import F_L1
    rx = solution.ecef
    v_rx = solution.velocity if solution.velocity is not None else np.zeros(3)
    values, unsteady = {}, []
    for k in channels:
        if k.f_carrier is None:
            continue
        i = int(np.searchsorted(k.sample, solution.sample))
        if not 100 <= i < len(k.sample) - 100:
            continue
        if _carrier_wander(k, i) > max_wander_hz:
            unsteady.append(k.prn)
            continue
        t = solution.t_gps
        dt = 0.5
        r1 = np.linalg.norm(satellite_position(k.eph, t - dt) - (rx - v_rx * dt))
        r2 = np.linalg.norm(satellite_position(k.eph, t + dt) - (rx + v_rx * dt))
        f_sig = k.carrier_hz
        orbit = -(r2 - r1) / (2 * dt) / C * f_sig
        measured = float(np.median(k.f_carrier[i - 100:i + 100]))
        # differences referred to L1, so that the crystal error is common to all
        values[k.prn] = {"orbit_hz": float(orbit), "measured_hz": measured,
                         "difference_hz": (measured - float(orbit)) * F_L1 / f_sig}
    if len(values) < 2:
        return None
    # stage 16: the second HackRF's carriers are in the first one's frame only as
    # well as the tie knows the crystal difference – each device its own median
    dev = {k.prn: getattr(k, "device", 0) for k in channels}
    groups: Dict[int, list] = {}
    for p in values:
        groups.setdefault(dev.get(p, 0), []).append(p)
    ref = groups.get(0) or next(iter(groups.values()))
    crystal = float(np.median([values[p]["difference_hz"] for p in ref]))
    for d, ps in groups.items():
        m = float(np.median([values[p]["difference_hz"] for p in ps])) if len(ps) >= 2 \
            and d else crystal
        for p in ps:
            values[p]["difference_hz"] -= m - crystal
    diff = np.array([w["difference_hz"] for w in values.values()])
    return {"satellites": values, "crystal_ppm": float(-crystal / F_L1 * 1e6),
            "spread_hz": float(diff.std()), "unsteady": unsteady}


# ---------------------------------------------------------------------------
# Summary and plausibility
# ---------------------------------------------------------------------------
def summary(solutions: Sequence[Solution], reference: Optional[str] = REFERENCE_LOCATOR,
            week: Optional[int] = None, leap_seconds: Optional[int] = None,
            channels: Optional[Sequence[Channel]] = None) -> dict:
    if not solutions:
        return {"epochs": 0}
    xs = np.array([l.ecef for l in solutions])
    mean = xs.mean(axis=0)
    lat, lon, h = ecef_to_lla(mean)
    r = enu_matrix(lat, lon)
    enu = (xs - mean) @ r.T
    t = np.array([l.t_rx for l in solutions])
    b = np.array([l.clock_m for l in solutions])
    drift = float(np.polyfit(t - t[0], b, 1)[0] / C * 1e6) if len(t) > 2 else None
    dops = {k: float(np.median([l.dop[k] for l in solutions])) for k in solutions[0].dop}
    ls = DEFAULT_LEAP_SECONDS if leap_seconds is None else leap_seconds
    t_gps = solutions[0].t_gps
    z = {
        "epochs": len(solutions),
        "ecef": [float(v) for v in mean],
        "lat": lat, "lon": lon, "height": h,
        "height_msl": geoid.above_sea_level(lat, lon, h),
        "locator": maidenhead(lat, lon, 8),
        "spread_m": {"east": float(enu[:, 0].std()), "north": float(enu[:, 1].std()),
                     "up": float(enu[:, 2].std())},
        "dop": dops,
        "satellites": sorted({p for l in solutions for p in l.sats}),
        "residuals_rms_m": float(np.median([l.rms for l in solutions])),
        "clock_drift_ppm": drift,
        "clock_error_ms": float(b[0] / C * 1e3),
        "gps_time": nav.gps_time_text(week, t_gps),
        "utc": nav.gps_time_text(week, t_gps - ls).replace(" GPS", " UTC"),
        "leap_seconds": ls,
    }
    moving = [l for l in solutions if l.velocity is not None]
    if moving:
        v = np.array([r @ l.velocity for l in moving])
        speed = np.hypot(v[:, 0], v[:, 1])
        drifts = [l.drift_mps for l in moving if l.drift_mps is not None]
        z["velocity"] = {
            "epochs": len(moving),
            "east": float(v[:, 0].mean()), "north": float(v[:, 1].mean()),
            "up": float(v[:, 2].mean()),
            "speed_mean": float(speed.mean()), "speed_max": float(speed.max()),
            "spread_mps": float(np.sqrt(v.var(axis=0).sum())),
            "doppler_drift_ppm": float(np.mean(drifts) / C * 1e6) if drifts else None,
        }
    z["solver"] = solutions[-1].kind
    z["smoothed"] = any(l.smoothed for l in solutions)
    icb = glonass_channel_bias(solutions)
    if icb:
        z["glonass_channels"] = icb
    if channels:
        middle = solutions[len(solutions) // 2]
        z["doppler"] = doppler_check(channels, middle)
    if reference:
        z["checks"] = check(z, reference)
    return z


def drift_usable(z: Optional[dict]) -> bool:
    """Is the clock drift of a summary good enough to be stored as start value?
    Only with a sound geometry: an underdetermined fix (PDOP ∞) or a bridged
    filter gives a drift that misleads the next search."""
    if not z or z.get("clock_drift_ppm") is None:
        return False
    pdop = z.get("dop", {}).get("pdop", float("inf"))
    return bool(np.isfinite(pdop) and pdop < 10 and z.get("residuals_rms_m", 1e9) < 50)


def check(z: dict, reference: str = REFERENCE_LOCATOR) -> List[dict]:
    """Plausibility check against a known locator and limits."""
    sq = maidenhead_square(reference)
    d = distance_m(z["lat"], z["lon"], sq["lat"], sq["lon"])
    inside = (sq["lat_min"] <= z["lat"] < sq["lat_max"] and
              sq["lon_min"] <= z["lon"] < sq["lon_max"])
    # half the diagonal of the square as tolerance
    half = distance_m(sq["lat_min"], sq["lon_min"], sq["lat_max"], sq["lon_max"]) / 2
    out = [
        {"ok": inside or d < half, "text": f"distance to centre of {reference}: {d / 1000:.2f} km "
                                           + ("(inside the square)" if inside
                                              else "(outside the square)")},
        {"ok": -500 < z["height"] < 3000, "text": f"height {z['height']:.0f} m above ellipsoid"},
        {"ok": z["residuals_rms_m"] < 50, "text": f"residuals (RMS) {z['residuals_rms_m']:.1f} m"},
        {"ok": z["dop"]["pdop"] < 10, "text": f"PDOP {z['dop']['pdop']:.1f}"},
    ]
    if z.get("clock_drift_ppm") is not None:
        out.append({"ok": abs(z["clock_drift_ppm"]) < 30,
                    "text": f"receiver clock drift {z['clock_drift_ppm']:+.3f} ppm"})
    dk = z.get("doppler")
    if dk and z.get("clock_drift_ppm") is not None:
        dev = abs(dk["crystal_ppm"] - z["clock_drift_ppm"])
        out.append({"ok": dev < 0.1 and dk["spread_hz"] < 20,
                    "text": f"Doppler check: crystal {dk['crystal_ppm']:+.3f} ppm from the carrier, "
                            f"deviation from clock drift {dev:.3f} ppm, spread "
                            f"{dk['spread_hz']:.1f} Hz"})
    return out


#: From this PDOP on a position is marked as uncertain. Error in space per PDOP [m]:
#: in three live runs with the antenna indoors (22/23 Dec 2026) 68 % were within 2.5,
#: 4.5 and 5.0 m, at PDOP 29 within 7.7 m. Around PDOP 10 the filter still held 1.6 m.
WEAK_PDOP = 15.0
ERROR_PER_PDOP_M = 5.0


def weak_geometry(dop: Optional[dict]) -> str:
    """Warning when the satellites stand too unfavourably for a good position, else ''."""
    pdop = float((dop or {}).get("pdop", 0.0) or 0.0)
    if pdop < WEAK_PDOP:
        return ""
    if not math.isfinite(pdop):
        return "weak satellite geometry: position uncertain"
    return (f"weak satellite geometry (PDOP {pdop:.0f}): position uncertain, error "
            f"about {round(pdop * ERROR_PER_PDOP_M, -1):.0f} m")


def result_dict(solutions: Sequence[Solution], summ: dict, source: str = "",
                notes: Sequence[str] = ()) -> dict:
    return {
        "stage": "position", "source": source, "summary": summ, "notes": list(notes),
        "epochs": [{
            "t_gps": l.t_gps, "sample": l.sample, "ecef": [float(v) for v in l.ecef],
            "lla": list(l.lla), "clock_m": l.clock_m, "satellites": l.sats,
            "residuals_m": {str(p): v for p, v in l.residuals.items()},
            "az_el": {str(p): list(v) for p, v in l.az_el.items()},
            "dop": l.dop, "rejected": {str(p): v for p, v in l.rejected.items()},
            "kind": l.kind, "smoothed": l.smoothed,
            "velocity_enu": None if l.velocity is None else [float(v) for v in l.velocity_enu],
            "drift_mps": l.drift_mps,
        } for l in solutions],
    }


# ---------------------------------------------------------------------------
# Orbit-consistent synthetic scenarios (for tests and experiments)
# ---------------------------------------------------------------------------
def signal_time(eph: dict, rx: np.ndarray, t_rx: float, iono: Optional[dict] = None,
                atmosphere: bool = True) -> Tuple[float, float, float]:
    """Satellite time t_SV that arrives at the receiver at GPS time t_rx.

    Returns (t_SV, azimuth, elevation). Inverse of the measurement equation.
    """
    t_tx = t_rx - 0.075
    lat, lon, h = ecef_to_lla(rx)
    for _ in range(8):
        sat = sagnac(satellite_position(eph, t_tx), t_rx - t_tx)
        travel = np.linalg.norm(sat - rx) / C
        az, el = azimuth_elevation(rx, sat)
        if atmosphere:
            travel += troposphere(el, h) / C
            k = klobuchar(iono or nav.EXAMPLE_IONO_UTC, lat, lon, az, el, t_rx % 86400)
            if eph.get("system") == "glonass":           # model scaled to the channel
                from .glonass import carrier
                k *= (1575.42e6 / carrier(eph["prn"])) ** 2
            elif eph.get("system") == "g2":
                from .g2 import carrier
                k *= (1575.42e6 / carrier(eph["prn"])) ** 2
            elif eph.get("system") in ("l5", "e5a", "b2a"):
                from .l5 import F_L5
                k *= (1575.42e6 / F_L5) ** 2
            elif eph.get("system") in ("e5b", "b2b"):
                from .e5b import F_E5B
                k *= (1575.42e6 / F_E5B) ** 2
            elif eph.get("system") == "l2c":
                from .l2c import F_L2
                k *= (1575.42e6 / F_L2) ** 2
            elif eph.get("system") == "b3i":
                from .b3i import F_B3I
                k *= (1575.42e6 / F_B3I) ** 2
            travel += k
        t_tx = t_rx - travel
    return t_tx + nav.clock_correction(eph, t_tx), az, el


def scenario_from_orbits(lat: float, lon: float, height: float, t_start: float, duration: float,
                         fs: float = 2e6, week: int = 2448, ppm: float = 0.5,
                         mask_deg: float = 15.0, max_sats: int = 7, cn0=(38.0, 45.0),
                         seed: int = 1, atmosphere: bool = True,
                         velocity_enu: Sequence[float] = (0.0, 0.0, 0.0),
                         b1i_sats: int = 0, glonass: bool = False, l5: bool = False,
                         e5a: bool = False, b2a: bool = False, b1i_geo: bool = False,
                         e5b: bool = False, b2b: bool = False, l2c: bool = False,
                         b3i: bool = False, b3i_geo: bool = False, g2: bool = False,
                         range_bias_m: Optional[Dict[int, float]] = None):
    """Signal scenario whose code phases, Dopplers and navigation data match a
    receiver at (lat, lon, height) and the example ephemerides.

    t_start is the GPS time (second of week) at the first sample. For every
    visible satellite the course of the received satellite time t_SV(τ) is
    computed and approximated quadratically: this yields code phase,
    Doppler, Doppler rate, bit position and transmit time of the first bit.

    velocity_enu (east, north, up) [m/s] moves the receiver in a straight
    line; the returned position is the one at the first sample.

    b1i_sats adds up to that many BeiDou B1I satellites (MEO/IGSO, example D1
    ephemerides); their signals lie on 1561.098 MHz – generate them with a
    Scenario of fc = b1i.F_CARRIER (separate band file). b1i_geo adds the
    visible GEOs (D2, beta; example orbits at the slot longitudes of d2nav).

    range_bias_m {B1I PRN: metres} delays the signal of these B1I satellites by
    an extra range – an error that the D2 equivalent clock correction Δt of the
    GEOs is meant to remove (test of the D2 corrections).

    l5 / e5a (stage 10): the L5 band at 1176.45 MHz with GPS L5 (CNAV) and/or
    Galileo E5a (F/NAV, example Galileo orbits) and/or BeiDou B2a (B-CNAV2,
    example BeiDou-3 MEO orbits); max_sats counts per system. e5b / b2b (stage 14):
    the same for the E5b band at 1207.14 MHz (I/NAV, B-CNAV3). l2c (stage 15): GPS
    L2C at 1227.60 MHz (CNAV). b3i (stage 19): BeiDou B3I at 1268.52 MHz (MEO/IGSO,
    D1), b3i_geo adds the visible GEOs (D2). g2 (stage 21): the GLONASS satellites on
    L2OF at 1245.78125 MHz instead of L1OF.
    """
    from .constants import F_CHIP, F_L1
    from .signalgen import SatSignal, Scenario
    rx = lla_to_ecef(lat, lon, height)
    v_ecef = enu_matrix(lat, lon).T @ np.asarray(velocity_enu, dtype=float)
    rng = np.random.default_rng(seed)
    toe = nav.toe_for(t_start)
    candidates = []
    for prn in range(1, 33):
        eph = nav.example_ephemeris(prn, toe, week)
        _, az, el = signal_time(eph, rx, t_start, atmosphere=False)
        if el >= mask_deg:
            candidates.append((el, prn, eph))
    l5_band = l5 or e5a or b2a
    e5b_band = e5b or b2b
    if bool(l5_band) + bool(e5b_band) + bool(l2c) + bool(b3i) > 1:
        raise ValueError("the L5 band, the E5b band, L2 and B3 need a recording each")
    if b3i:                                     # stage 19: the B1I satellites on B3I
        candidates, b1i_sats, b1i_geo = [], max_sats, b3i_geo
    if l2c:                                     # stage 15
        from . import cnav
        candidates = [(el, prn, cnav.example_ephemeris(prn, toe, week, "l2c"))
                      for el, prn, _ in candidates]
    if l5_band or e5b_band:                     # stage 10: L5 band (GPS L5, Galileo E5a, BeiDou B2a)
        from . import cnav, fnav
        from .inav import GST_WEEK_OFFSET
        gps = sorted(candidates, key=lambda c: -c[0])[:max_sats] if l5 else []
        candidates = [(el, prn, cnav.example_ephemeris(prn, toe, week)) for el, prn, _ in gps]
        if e5a or e5b:
            from . import inav
            example = inav.example_ephemeris_e5b if e5b else fnav.example_ephemeris
            gal = []
            for prn in range(1, 37):
                eph = example(prn, toe, week - GST_WEEK_OFFSET)
                _, az, el = signal_time(eph, rx, t_start, atmosphere=False)
                if el >= mask_deg:
                    gal.append((el, prn, eph))
            candidates += sorted(gal, key=lambda c: -c[0])[:max_sats]
        if b2a or b2b:
            from . import b2a as b2m, bcnav2, bcnav3
            msg = bcnav3 if b2b else bcnav2
            toe_b = nav.toe_for((t_start - bcnav2.BDT_GPS_S) % nav.WEEK_S)
            bds = []
            for prn in b2m.PRNS:
                eph = msg.example_ephemeris(prn, toe_b, week - bcnav2.BDT_WEEK_OFFSET)
                _, az, el = signal_time(eph, rx, t_start, atmosphere=False)
                # the example orbits repeat after 24 PRNs: keep one satellite per orbit
                if el >= mask_deg and all(abs(el - o[0]) > 0.01 for o in bds):
                    bds.append((el, prn, eph))
            candidates += sorted(bds, key=lambda c: -c[0])[:max_sats]
    if glonass or g2:               # stage 9: GLONASS band only (example slots 1–24)
        from . import gnav
        candidates = []
        for slot, k in gnav.SLOT_CHANNEL.items():
            eph = gnav.example_for(k + 8, week, t_start, slot)
            if g2:                              # stage 21: same message, other carriers
                eph["system"] = "g2"
            _, az, el = signal_time(eph, rx, t_start, atmosphere=False)
            if el >= mask_deg:
                candidates.append((el, k + 8, eph))
    candidates.sort(key=lambda c: -c[0])
    if not (l5_band or e5b_band):
        candidates = candidates[:max_sats]
    if b1i_sats:
        from . import b1i, d1nav
        toe_b = nav.toe_for((t_start - d1nav.BDT_GPS_S) % nav.WEEK_S)
        more = []
        for prn in b1i.PRNS:
            if b1i.is_geo(prn):
                continue
            eph = d1nav.position_ephemeris(
                d1nav.example_ephemeris(prn, toe_b, week - d1nav.BDT_WEEK_OFFSET), prn)
            _, az, el = signal_time(eph, rx, t_start, atmosphere=False)
            # the example orbits repeat after 24 PRNs: keep one satellite per orbit
            if el >= mask_deg and all(abs(el - o[0]) > 0.01 for o in more):
                more.append((el, prn, eph))
        candidates += sorted(more, key=lambda c: -c[0])[:b1i_sats]
    if b1i_geo:
        from . import b1i, d1nav, d2nav
        toe_b = nav.toe_for((t_start - d1nav.BDT_GPS_S) % nav.WEEK_S)
        for prn in b1i.PRNS:
            if not b1i.is_geo(prn):
                continue
            eph = d1nav.position_ephemeris(
                d2nav.example_ephemeris(prn, toe_b, week - d1nav.BDT_WEEK_OFFSET), prn)
            _, az, el = signal_time(eph, rx, t_start, atmosphere=False)
            if el >= mask_deg:
                candidates.append((el, prn, eph))
    if b3i:                                     # same message, clock without T_GD
        candidates = [(el, prn, dict(eph, system="b3i", tgd=0.0)) for el, prn, eph in candidates]
    sats = []
    tau = np.linspace(0.0, duration, 9)
    for el, prn, eph in candidates:
        tsv = np.array([signal_time(eph, rx + v_ecef * x, t_start + x, atmosphere=atmosphere)[0]
                        for x in tau])
        if range_bias_m and eph.get("system") == "b1i":
            tsv = tsv - range_bias_m.get(prn, 0.0) / C          # longer path: older signal
        h2, h1, h0 = np.polyfit(tau, tsv - t_start - tau, 2)
        c0 = t_start + h0                              # satellite time at τ = 0
        m = math.ceil(c0 / 0.001)
        if eph.get("system") in ("glonass", "g2"):     # strings placed from the transmit time
            from . import g2 as g2m, glonass as g1m
            gl = g2m if g2 else g1m
            f = gl.carrier(prn)
            sats.append(SatSignal(prn=prn, system=eph["system"], doppler=h1 * f,
                                  doppler_rate=2 * h2 * f, code_phase=gl.F_CHIP * (0.001 * m - c0),
                                  cn0=float(rng.uniform(*cn0)),
                                  carrier_phase=float(rng.uniform(0, 2 * math.pi)),
                                  nav_tow_s=0.001 * m, nav_week=week, slot=eph["slot"]))
            continue
        if eph.get("system") in ("l5", "e5a", "b2a", "e5b", "b2b", "l2c"):   # from the transmit time
            from . import e5b as e5bm, l2c as l2m, l5 as l5m
            f = l2m.F_L2 if l2c else e5bm.F_E5B if e5b_band else l5m.F_L5
            sats.append(SatSignal(prn=prn, system=eph["system"], doppler=h1 * f,
                                  doppler_rate=2 * h2 * f,
                                  code_phase=(l2m if l2c else l5m).F_CHIP * (0.001 * m - c0),
                                  cn0=float(rng.uniform(*cn0)),
                                  carrier_phase=float(rng.uniform(0, 2 * math.pi)),
                                  nav_tow_s=0.001 * m, nav_week=week))
            continue
        if eph.get("system") in ("b1i", "b3i"):        # D1: the generator places the bits
            from . import b1i as b1, b3i as b3          # from the transmit time itself
            b1 = b3 if b3i else b1
            f = b1.F_CARRIER
            sats.append(SatSignal(prn=prn, system=eph["system"], doppler=h1 * f, doppler_rate=2 * h2 * f,
                                  code_phase=b1.F_CHIP * (0.001 * m - c0),
                                  cn0=float(rng.uniform(*cn0)),
                                  carrier_phase=float(rng.uniform(0, 2 * math.pi)),
                                  nav_tow_s=0.001 * m, nav_week=week))
            continue
        code_phase = F_CHIP * (0.001 * m - c0)
        off = m % CODES_PER_BIT
        sats.append(SatSignal(prn=prn, doppler=h1 * F_L1, doppler_rate=2 * h2 * F_L1,
                              code_phase=code_phase, cn0=float(rng.uniform(*cn0)),
                              carrier_phase=float(rng.uniform(0, 2 * math.pi)),
                              bit_offset_ms=off, nav_tow_s=0.001 * (m - off), nav_week=week))
    if g2:
        from .g2 import F_CENTER
        return Scenario(fs=fs, ppm=ppm, seed=seed, sats=sats, fc=F_CENTER), rx
    if glonass:
        from .glonass import F_CENTER
        return Scenario(fs=fs, ppm=ppm, seed=seed, sats=sats, fc=F_CENTER), rx
    if b3i:
        from .b3i import F_B3I
        return Scenario(fs=fs, ppm=ppm, seed=seed, sats=sats, fc=F_B3I), rx
    if l2c:
        from .l2c import F_L2
        return Scenario(fs=fs, ppm=ppm, seed=seed, sats=sats, fc=F_L2), rx
    if e5b_band:
        from .e5b import F_E5B
        return Scenario(fs=fs, ppm=ppm, seed=seed, sats=sats, fc=F_E5B), rx
    if l5_band:
        from .l5 import F_L5
        return Scenario(fs=fs, ppm=ppm, seed=seed, sats=sats, fc=F_L5), rx
    return Scenario(fs=fs, ppm=ppm, seed=seed, sats=sats), rx
