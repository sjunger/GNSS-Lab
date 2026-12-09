"""Stufe 4 – Positionsbestimmung aus Pseudoentfernungen.

Pseudoentfernung
----------------
Das Tracking liefert für jede Codeperiode das Sample, an dem sie eintrifft.
Stufe 3 liefert für eine dieser Codeperioden die Sendezeit (Satellitenzeit).
Da jede Codeperiode genau 1 ms Satellitenzeit dauert, ist damit für jedes
Sample S bekannt, welche Satellitenzeit t_SV(S) gerade empfangen wird
(zwischen zwei Codebeginnen linear interpoliert).

Zu einem gemeinsamen Empfangszeitpunkt (Epoche, Sample S) gilt für jeden
Satelliten

    ρ = c · (t_Empf − t_SV) = |r_Sat − r_Empf| + b − c·Δt_SV + I + T

mit dem unbekannten Uhrfehler b des Empfängers (in Metern), der Satelliten-
uhrkorrektur Δt_SV (Stufe 3), der Ionosphärenverzögerung I (Klobuchar) und
der Troposphärenverzögerung T. Unbekannt sind x, y, z und b – mit
mindestens 4 Satelliten lösbar.

Lösung
------
Linearisierte kleinste Quadrate, iteriert (Gauß-Newton), Start im
Erdmittelpunkt. Die Satellitenposition wird zur Sendezeit berechnet und um
die Erddrehung während der Laufzeit gedreht (Sagnac-Effekt, bis ≈30 m).

Genauigkeitsmaß DOP
-------------------
(HᵀH)⁻¹ beschreibt, wie Messfehler in die Lösung eingehen. Die Wurzeln der
Diagonale im lokalen Ost-Nord-Oben-System ergeben HDOP (horizontal), VDOP
(vertikal), PDOP (3D), TDOP (Uhr) und GDOP (alles). Stehen alle
Satelliten auf einer Himmelsseite, wird der DOP groß.
"""

from __future__ import annotations

import math
from dataclasses import dataclass, field
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np

from . import navigation as nav
from .konstanten import C, CODES_PRO_BIT

# WGS-84
WGS_A = 6378137.0
WGS_F = 1 / 298.257223563
WGS_E2 = WGS_F * (2 - WGS_F)

REFERENZ_LOCATOR = "JO31jf"
SCHALTSEKUNDEN_STANDARD = 18       # GPS − UTC seit 2017


# ---------------------------------------------------------------------------
# Koordinaten
# ---------------------------------------------------------------------------
def lla_zu_ecef(lat_grad: float, lon_grad: float, hoehe: float = 0.0) -> np.ndarray:
    lat, lon = math.radians(lat_grad), math.radians(lon_grad)
    n = WGS_A / math.sqrt(1 - WGS_E2 * math.sin(lat) ** 2)
    return np.array([(n + hoehe) * math.cos(lat) * math.cos(lon),
                     (n + hoehe) * math.cos(lat) * math.sin(lon),
                     (n * (1 - WGS_E2) + hoehe) * math.sin(lat)])


def ecef_zu_lla(x: Sequence[float]) -> Tuple[float, float, float]:
    """ECEF [m] -> (Breite [°], Länge [°], Höhe über Ellipsoid [m]), iterativ."""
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
        lat_neu = math.atan2(z, p * (1 - WGS_E2 * n / (n + h)))
        if abs(lat_neu - lat) < 1e-12:
            lat = lat_neu
            break
        lat = lat_neu
    return math.degrees(lat), math.degrees(lon), h


def enu_matrix(lat_grad: float, lon_grad: float) -> np.ndarray:
    """Drehmatrix ECEF -> lokales Ost-Nord-Oben."""
    la, lo = math.radians(lat_grad), math.radians(lon_grad)
    return np.array([[-math.sin(lo), math.cos(lo), 0.0],
                     [-math.sin(la) * math.cos(lo), -math.sin(la) * math.sin(lo), math.cos(la)],
                     [math.cos(la) * math.cos(lo), math.cos(la) * math.sin(lo), math.sin(la)]])


def azimut_elevation(empf: np.ndarray, sat: np.ndarray) -> Tuple[float, float]:
    """Azimut und Elevation [°] des Satelliten vom Empfänger aus."""
    lat, lon, _ = ecef_zu_lla(empf)
    e, n, u = enu_matrix(lat, lon) @ (sat - empf)
    return math.degrees(math.atan2(e, n)) % 360.0, math.degrees(math.atan2(u, math.hypot(e, n)))


def maidenhead(lat: float, lon: float, stellen: int = 6) -> str:
    """QTH-Locator (4, 6 oder 8 Zeichen)."""
    lon = min(max(lon + 180.0, 0.0), 360.0 - 1e-9)
    lat = min(max(lat + 90.0, 0.0), 180.0 - 1e-9)
    s = chr(ord("A") + int(lon // 20)) + chr(ord("A") + int(lat // 10))
    s += str(int(lon % 20 // 2)) + str(int(lat % 10 // 1))
    if stellen >= 6:
        s += chr(ord("a") + int(lon % 2 * 12)) + chr(ord("a") + int(lat % 1 * 24))
    if stellen >= 8:
        s += str(int(lon % (2 / 24) * 120)) + str(int(lat % (1 / 24) * 240))
    return s


def maidenhead_feld(loc: str) -> dict:
    """Mittelpunkt und Grenzen eines Locators."""
    loc = loc.strip()
    if len(loc) not in (4, 6, 8):
        raise ValueError(f"Locator '{loc}' muss 4, 6 oder 8 Zeichen haben")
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


def abstand_m(lat1, lon1, lat2, lon2) -> float:
    """Entfernung über die Erdoberfläche (Haversine, Kugel mit mittlerem Radius)."""
    r = 6371008.8
    p1, p2 = math.radians(lat1), math.radians(lat2)
    dp, dl = p2 - p1, math.radians(lon2 - lon1)
    a = math.sin(dp / 2) ** 2 + math.cos(p1) * math.cos(p2) * math.sin(dl / 2) ** 2
    return 2 * r * math.asin(math.sqrt(a))


# ---------------------------------------------------------------------------
# Satellitenbahn und Ausbreitung
# ---------------------------------------------------------------------------
def satellitenposition(eph: dict, t: float) -> np.ndarray:
    """ECEF-Position [m] zur GPS-Sendezeit t (Sekunde der Woche), IS-GPS-200 Tab. 20-IV."""
    a = eph["sqrt_a"] ** 2
    tk = nav._zeitdiff(t, eph["toe"])
    e = eph["e"]
    ek = nav.exzentrische_anomalie(eph, t)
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


def sagnac(sat: np.ndarray, laufzeit: float) -> np.ndarray:
    """Satellitenposition ins Erdsystem zum Empfangszeitpunkt drehen."""
    th = nav.OMEGA_E * laufzeit
    c, s = math.cos(th), math.sin(th)
    return np.array([c * sat[0] + s * sat[1], -s * sat[0] + c * sat[1], sat[2]])


def klobuchar(iono: dict, lat: float, lon: float, az: float, el: float, t_gps: float) -> float:
    """Ionosphärenverzögerung auf L1 [s] nach dem Klobuchar-Modell (IS-GPS-200 20.3.3.5.2.5)."""
    e = el / 180.0                                     # Halbkreise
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


def troposphaere(el: float, hoehe: float = 0.0) -> float:
    """Troposphärenverzögerung [m]: 2,47 m im Zenit, einfache Abbildungsfunktion."""
    h = min(max(hoehe, -500.0), 9000.0)
    return 2.47 * math.exp(-h / 8000.0) / (math.sin(math.radians(max(el, 0.5))) + 0.0121)


# ---------------------------------------------------------------------------
# Messungen aus Tracking + Navigationsdaten
# ---------------------------------------------------------------------------
@dataclass
class Kanal:
    """Alles, was für die Pseudoentfernung eines Satelliten nötig ist."""
    prn: int
    eph: dict
    sample: np.ndarray            # Beginn jeder Codeperiode [Sample]
    gueltig: np.ndarray           # Codeperiode verwendbar
    k_marke: int                  # Codeperiode mit bekannter Sendezeit
    tow_marke: float              # deren Satellitenzeit [s der Woche]
    f_traeger: Optional[np.ndarray] = None   # gemessene Trägerfrequenz [Hz] je Codeperiode

    def t_sv(self, s: float) -> Optional[float]:
        """Satellitenzeit, die am Sample s empfangen wird (None außerhalb/ungültig)."""
        k = int(np.searchsorted(self.sample, s, side="right")) - 1
        if k < 0 or k >= len(self.sample) - 1 or not (self.gueltig[k] and self.gueltig[k + 1]):
            return None
        anteil = (s - self.sample[k]) / (self.sample[k + 1] - self.sample[k])
        return self.tow_marke + 0.001 * (k - self.k_marke + anteil)


def kanaele_aus(spuren: Sequence, navkanaele: Sequence[nav.NavKanal],
                einschwing_s: float = 0.5) -> Tuple[List[Kanal], List[str]]:
    """Verbindet Tracking-Spuren mit Zeitmarke und Ephemeride. Rückgabe (Kanäle, Hinweise)."""
    out, hinweise = [], []
    nk = {k.prn: k for k in navkanaele}
    for sp in spuren:
        k = nk.get(sp.prn)
        if k is None:
            continue
        zm = k.zeitmarke()
        if k.ephemeride is None or zm is None:
            hinweise.append(f"PRN {sp.prn}: " + ("keine Zeitmarke" if zm is None
                                                  else "keine vollständige Ephemeride"))
            continue
        if k.ephemeride.get("gesundheit", 0) != 0:
            hinweise.append(f"PRN {sp.prn}: Satellit als ungesund markiert – nicht verwendet")
            continue
        d = sp.daten
        smp = d["sample"].astype(np.float64)
        ok = smp >= einschwing_s * sp.fs
        cn0 = d.get("cn0")
        if cn0 is not None:
            ok &= ~np.isnan(cn0) | (smp < (einschwing_s + 0.3) * sp.fs)
        out.append(Kanal(sp.prn, k.ephemeride, smp, ok, zm["periode"], zm["tow_s"],
                         d.get("f_traeger")))
    return out, hinweise


# ---------------------------------------------------------------------------
# Lösung
# ---------------------------------------------------------------------------
@dataclass
class Loesung:
    t_empf: float                      # Empfängerzeit der Epoche (mit Uhrfehler) [s der Woche]
    sample: float
    ecef: np.ndarray
    uhr_m: float                       # Uhrfehler des Empfängers × c [m]
    sats: List[int]
    residuen: Dict[int, float]         # gemessen − berechnet [m]
    az_el: Dict[int, Tuple[float, float]]
    dop: Dict[str, float]
    verworfen: Dict[int, str] = field(default_factory=dict)
    iterationen: int = 0

    @property
    def t_gps(self) -> float:
        return self.t_empf - self.uhr_m / C

    @property
    def lla(self) -> Tuple[float, float, float]:
        return ecef_zu_lla(self.ecef)

    @property
    def rms(self) -> float:
        r = np.array(list(self.residuen.values()))
        return float(np.sqrt(np.mean(r ** 2))) if r.size else float("nan")


@dataclass
class Korrekturen:
    ionosphaere: bool = True
    troposphaere: bool = True
    sagnac: bool = True
    uhr: bool = True
    iono_parameter: Optional[dict] = None     # None -> Standardwerte


def _ausgleich(mess: List[Tuple[int, float]], ephs: Dict[int, dict], t_empf: float,
               kor: Korrekturen, max_iter: int = 15):
    """Gauß-Newton-Lösung. Rückgabe (x, b, H, Residuen, az_el, iterationen)."""
    x = np.zeros(3)
    b = 0.0
    iono = kor.iono_parameter or nav.BEISPIEL_IONO_UTC
    n = len(mess)
    for it in range(1, max_iter + 1):
        h = np.zeros((n, 4))
        dz = np.zeros(n)
        az_el = {}
        nah = np.linalg.norm(x) > 6.0e6
        lat = lon = hoehe = 0.0
        if nah:
            lat, lon, hoehe = ecef_zu_lla(x)
        for j, (prn, tsv) in enumerate(mess):
            eph = ephs[prn]
            dtsv = nav.uhrkorrektur(eph, tsv) if kor.uhr else 0.0
            sat = satellitenposition(eph, tsv - dtsv)
            lauf = np.linalg.norm(sat - x) / C if nah else 0.075
            if kor.sagnac:
                sat = sagnac(sat, lauf)
            d = sat - x
            r = float(np.linalg.norm(d))
            verz = 0.0
            if nah:
                az, el = azimut_elevation(x, sat)
                az_el[prn] = (az, el)
                if kor.troposphaere:
                    verz += troposphaere(el, hoehe)
                if kor.ionosphaere:
                    verz += C * klobuchar(iono, lat, lon, az, el, (tsv - dtsv + lauf) % 86400)
            dz[j] = C * (t_empf - tsv) - (r + b - C * dtsv + verz)
            h[j, :3] = -d / r
            h[j, 3] = 1.0
        dx, *_ = np.linalg.lstsq(h, dz, rcond=None)
        x = x + dx[:3]
        b += dx[3]
        if np.linalg.norm(dx) < 1e-4 and nah:
            break
    # Residuen nach dem letzten Schritt
    res = dz - h @ dx
    return x, b, h, {p: float(v) for (p, _), v in zip(mess, res)}, az_el, it


def _dop(h: np.ndarray, x: np.ndarray) -> Dict[str, float]:
    try:
        q = np.linalg.inv(h.T @ h)
    except np.linalg.LinAlgError:
        return {k: float("inf") for k in ("gdop", "pdop", "hdop", "vdop", "tdop")}
    lat, lon, _ = ecef_zu_lla(x)
    r = enu_matrix(lat, lon)
    qe = r @ q[:3, :3] @ r.T
    return {"gdop": float(np.sqrt(np.trace(q))), "pdop": float(np.sqrt(np.trace(q[:3, :3]))),
            "hdop": float(np.sqrt(qe[0, 0] + qe[1, 1])), "vdop": float(np.sqrt(qe[2, 2])),
            "tdop": float(np.sqrt(q[3, 3]))}


def loese(mess: List[Tuple[int, float]], ephs: Dict[int, dict], t_empf: float,
          kor: Optional[Korrekturen] = None, maske_grad: float = 5.0,
          sample: float = 0.0, max_residuum: float = 300.0) -> Optional[Loesung]:
    """Position zu einer Epoche aus (PRN, Satellitenzeit)-Paaren.

    Satelliten unter der Elevationsmaske werden verworfen; bei mehr als vier
    Satelliten wird ein grober Ausreißer (Residuum > max_residuum) entfernt.
    """
    kor = kor or Korrekturen()
    verworfen: Dict[int, str] = {}
    mess = list(mess)
    for _ in range(len(mess)):
        if len(mess) < 4:
            return None
        x, b, h, res, az_el, it = _ausgleich(mess, ephs, t_empf, kor)
        if np.linalg.norm(x) < 6.0e6 or np.linalg.norm(x) > 7.0e6:
            return None                                  # nicht auf der Erde
        tief = [p for p, _ in mess if az_el.get(p, (0, 90))[1] < maske_grad]
        if tief and len(mess) - len(tief) >= 4:
            for p in tief:
                verworfen[p] = f"Elevation {az_el[p][1]:.1f}° unter Maske"
            mess = [m for m in mess if m[0] not in tief]
            continue
        schlimmster = max(res, key=lambda p: abs(res[p]))
        if abs(res[schlimmster]) > max_residuum and len(mess) > 4:
            verworfen[schlimmster] = f"Residuum {res[schlimmster]:+.0f} m"
            mess = [m for m in mess if m[0] != schlimmster]
            continue
        return Loesung(t_empf=t_empf, sample=sample, ecef=x, uhr_m=b, sats=[p for p, _ in mess],
                       residuen=res, az_el=az_el, dop=_dop(h, x), verworfen=verworfen,
                       iterationen=it)
    return None


def positionen(kanaele: Sequence[Kanal], fs: float, intervall: float = 1.0,
               kor: Optional[Korrekturen] = None, maske_grad: float = 5.0) -> List[Loesung]:
    """Lösungen in festem Zeitraster über die gemeinsame Messdauer."""
    if len(kanaele) < 4:
        return []
    beginn = max(k.sample[np.argmax(k.gueltig)] for k in kanaele)
    ende = min(k.sample[-2] for k in kanaele)
    ephs = {k.prn: k.eph for k in kanaele}
    out: List[Loesung] = []
    t0 = None
    s = beginn
    while s <= ende:
        mess = [(k.prn, t) for k in kanaele if (t := k.t_sv(s)) is not None]
        if len(mess) >= 4:
            if t0 is None:
                # Empfängeruhr willkürlich setzen: ≈ 70 ms nach der frühesten Sendezeit
                t0 = max(t for _, t in mess) + 0.070 - s / fs
            lsg = loese(mess, ephs, t0 + s / fs, kor, maske_grad, sample=s)
            if lsg is not None:
                out.append(lsg)
        s += intervall * fs
    return out


def doppler_kontrolle(kanaele: Sequence[Kanal], loesung: Loesung) -> Optional[dict]:
    """Unabhängige Prüfung über den Träger: Bahn-Doppler gegen gemessenen Doppler.

    Mit bekannter Position folgt der Doppler jedes Satelliten aus seiner
    Bahn. Die gemessene Trägerfrequenz weicht davon um −ε·f_L1 ab (Quarzfehler
    ε des Empfängers, gemeinsam für alle Satelliten). Stimmt das daraus
    bestimmte ε mit der Uhrdrift aus den Pseudoentfernungen überein, passen
    Position, Bahnen und Messungen zusammen.
    """
    from .konstanten import F_L1
    empf = loesung.ecef
    werte = {}
    for k in kanaele:
        if k.f_traeger is None:
            continue
        i = int(np.searchsorted(k.sample, loesung.sample))
        if not 100 <= i < len(k.sample) - 100:
            continue
        t = loesung.t_gps
        dt = 0.5
        r1 = np.linalg.norm(satellitenposition(k.eph, t - dt) - empf)
        r2 = np.linalg.norm(satellitenposition(k.eph, t + dt) - empf)
        bahn = -(r2 - r1) / (2 * dt) / C * F_L1
        gemessen = float(np.median(k.f_traeger[i - 100:i + 100]))
        werte[k.prn] = {"bahn_hz": float(bahn), "gemessen_hz": gemessen,
                        "differenz_hz": gemessen - float(bahn)}
    if len(werte) < 2:
        return None
    diff = np.array([w["differenz_hz"] for w in werte.values()])
    return {"satelliten": werte, "quarz_ppm": float(-np.median(diff) / F_L1 * 1e6),
            "streuung_hz": float(diff.std())}


# ---------------------------------------------------------------------------
# Zusammenfassung und Plausibilität
# ---------------------------------------------------------------------------
def zusammenfassung(loesungen: Sequence[Loesung], referenz: Optional[str] = REFERENZ_LOCATOR,
                    woche: Optional[int] = None, schaltsekunden: Optional[int] = None,
                    kanaele: Optional[Sequence[Kanal]] = None) -> dict:
    if not loesungen:
        return {"epochen": 0}
    xs = np.array([l.ecef for l in loesungen])
    mittel = xs.mean(axis=0)
    lat, lon, h = ecef_zu_lla(mittel)
    r = enu_matrix(lat, lon)
    enu = (xs - mittel) @ r.T
    t = np.array([l.t_empf for l in loesungen])
    b = np.array([l.uhr_m for l in loesungen])
    drift = float(np.polyfit(t - t[0], b, 1)[0] / C * 1e6) if len(t) > 2 else None
    dops = {k: float(np.median([l.dop[k] for l in loesungen])) for k in loesungen[0].dop}
    ls = SCHALTSEKUNDEN_STANDARD if schaltsekunden is None else schaltsekunden
    t_gps = loesungen[0].t_gps
    z = {
        "epochen": len(loesungen),
        "ecef": [float(v) for v in mittel],
        "breite": lat, "laenge": lon, "hoehe": h,
        "locator": maidenhead(lat, lon, 8),
        "streuung_m": {"ost": float(enu[:, 0].std()), "nord": float(enu[:, 1].std()),
                       "oben": float(enu[:, 2].std())},
        "dop": dops,
        "satelliten": sorted({p for l in loesungen for p in l.sats}),
        "residuen_rms_m": float(np.median([l.rms for l in loesungen])),
        "uhrdrift_ppm": drift,
        "uhrfehler_ms": float(b[0] / C * 1e3),
        "gps_zeit": nav.gps_zeit_text(woche, t_gps),
        "utc": nav.gps_zeit_text(woche, t_gps - ls).replace(" GPS", " UTC"),
        "schaltsekunden": ls,
    }
    if kanaele:
        mitte = loesungen[len(loesungen) // 2]
        z["doppler"] = doppler_kontrolle(kanaele, mitte)
    if referenz:
        z["pruefung"] = pruefe(z, referenz)
    return z


def pruefe(z: dict, referenz: str = REFERENZ_LOCATOR) -> List[dict]:
    """Plausibilitätsprüfung gegen einen bekannten Locator und Grenzwerte."""
    feld = maidenhead_feld(referenz)
    d = abstand_m(z["breite"], z["laenge"], feld["lat"], feld["lon"])
    im_feld = (feld["lat_min"] <= z["breite"] < feld["lat_max"] and
               feld["lon_min"] <= z["laenge"] < feld["lon_max"])
    # halbe Diagonale des Feldes als Toleranz
    halb = abstand_m(feld["lat_min"], feld["lon_min"], feld["lat_max"], feld["lon_max"]) / 2
    out = [
        {"ok": im_feld or d < halb, "text": f"Abstand zur Mitte von {referenz}: {d / 1000:.2f} km "
                                            + ("(im Feld)" if im_feld else "(außerhalb des Feldes)")},
        {"ok": -500 < z["hoehe"] < 3000, "text": f"Höhe {z['hoehe']:.0f} m über Ellipsoid"},
        {"ok": z["residuen_rms_m"] < 50, "text": f"Residuen (RMS) {z['residuen_rms_m']:.1f} m"},
        {"ok": z["dop"]["pdop"] < 10, "text": f"PDOP {z['dop']['pdop']:.1f}"},
    ]
    if z.get("uhrdrift_ppm") is not None:
        out.append({"ok": abs(z["uhrdrift_ppm"]) < 30,
                    "text": f"Empfängeruhr-Drift {z['uhrdrift_ppm']:+.3f} ppm"})
    dk = z.get("doppler")
    if dk and z.get("uhrdrift_ppm") is not None:
        abw = abs(dk["quarz_ppm"] - z["uhrdrift_ppm"])
        out.append({"ok": abw < 0.1 and dk["streuung_hz"] < 20,
                    "text": f"Doppler-Kontrolle: Quarz {dk['quarz_ppm']:+.3f} ppm aus dem Träger, "
                            f"Abweichung zur Uhrdrift {abw:.3f} ppm, Streuung "
                            f"{dk['streuung_hz']:.1f} Hz"})
    return out


def ergebnis_dict(loesungen: Sequence[Loesung], zus: dict, quelle: str = "",
                  hinweise: Sequence[str] = ()) -> dict:
    return {
        "stufe": "position", "quelle": quelle, "zusammenfassung": zus, "hinweise": list(hinweise),
        "epochen": [{
            "t_gps": l.t_gps, "sample": l.sample, "ecef": [float(v) for v in l.ecef],
            "lla": list(l.lla), "uhr_m": l.uhr_m, "satelliten": l.sats,
            "residuen_m": {str(p): v for p, v in l.residuen.items()},
            "az_el": {str(p): list(v) for p, v in l.az_el.items()},
            "dop": l.dop, "verworfen": {str(p): v for p, v in l.verworfen.items()},
        } for l in loesungen],
    }


# ---------------------------------------------------------------------------
# Bahnkonsistente synthetische Szenarien (für Tests und Ausprobieren)
# ---------------------------------------------------------------------------
def signalzeit(eph: dict, empf: np.ndarray, t_empf: float, iono: Optional[dict] = None,
               atmosphaere: bool = True) -> Tuple[float, float, float]:
    """Satellitenzeit t_SV, die zur GPS-Zeit t_empf am Empfänger eintrifft.

    Rückgabe (t_SV, Azimut, Elevation). Inverse der Messgleichung.
    """
    t_tx = t_empf - 0.075
    lat, lon, h = ecef_zu_lla(empf)
    for _ in range(8):
        sat = sagnac(satellitenposition(eph, t_tx), t_empf - t_tx)
        lauf = np.linalg.norm(sat - empf) / C
        az, el = azimut_elevation(empf, sat)
        if atmosphaere:
            lauf += troposphaere(el, h) / C
            lauf += klobuchar(iono or nav.BEISPIEL_IONO_UTC, lat, lon, az, el, t_empf % 86400)
        t_tx = t_empf - lauf
    return t_tx + nav.uhrkorrektur(eph, t_tx), az, el


def szenario_aus_bahnen(lat: float, lon: float, hoehe: float, t_start: float, dauer: float,
                        fs: float = 2e6, woche: int = 2448, ppm: float = 0.5,
                        maske_grad: float = 15.0, max_sats: int = 7, cn0=(38.0, 45.0),
                        seed: int = 1, atmosphaere: bool = True):
    """Signal-Szenario, dessen Codephasen, Doppler und Navigationsdaten zu einem
    Empfänger an (lat, lon, hoehe) und den Beispiel-Ephemeriden passen.

    t_start ist die GPS-Zeit (Sekunde der Woche) am ersten Sample. Für jeden
    sichtbaren Satelliten wird der Verlauf der empfangenen Satellitenzeit
    t_SV(τ) berechnet und quadratisch angenähert: daraus folgen Codephase,
    Doppler, Doppler-Rate, Bitlage und Sendezeit des ersten Bits.
    """
    from .konstanten import F_CHIP, F_L1
    from .signalgen import SatSignal, Szenario
    empf = lla_zu_ecef(lat, lon, hoehe)
    rng = np.random.default_rng(seed)
    toe = nav.toe_fuer(t_start)
    kandidaten = []
    for prn in range(1, 33):
        eph = nav.beispiel_ephemeride(prn, toe, woche)
        _, az, el = signalzeit(eph, empf, t_start, atmosphaere=False)
        if el >= maske_grad:
            kandidaten.append((el, prn, eph))
    kandidaten.sort(reverse=True)
    sats = []
    tau = np.linspace(0.0, dauer, 9)
    for el, prn, eph in kandidaten[:max_sats]:
        tsv = np.array([signalzeit(eph, empf, t_start + x, atmosphaere=atmosphaere)[0] for x in tau])
        h2, h1, h0 = np.polyfit(tau, tsv - t_start - tau, 2)
        c0 = t_start + h0                              # Satellitenzeit bei τ = 0
        m = math.ceil(c0 / 0.001)
        code_phase = F_CHIP * (0.001 * m - c0)
        off = m % CODES_PRO_BIT
        sats.append(SatSignal(prn=prn, doppler=h1 * F_L1, doppler_rate=2 * h2 * F_L1,
                              code_phase=code_phase, cn0=float(rng.uniform(*cn0)),
                              carrier_phase=float(rng.uniform(0, 2 * math.pi)),
                              bit_offset_ms=off, nav_tow_s=0.001 * (m - off), nav_woche=woche))
    return Szenario(fs=fs, ppm=ppm, seed=seed, sats=sats), empf
