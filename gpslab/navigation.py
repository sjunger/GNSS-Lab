"""Stufe 3 – Navigationsnachricht: Bits, Subframes, Parität, Ephemeriden.

Aufbau der Nachricht (IS-GPS-200)
---------------------------------
Jeder Satellit sendet mit 50 bit/s (ein Bit = 20 Codeperioden) eine
Nachricht aus Subframes zu je 300 Bit (6 s). Ein Subframe besteht aus
10 Wörtern zu 30 Bit: 24 Datenbits + 6 Paritätsbits (Hamming-Code).

* Wort 1 – TLM: Präambel 10001011, Telemetrienachricht
* Wort 2 – HOW: TOW-Zähler (Sendezeit des nächsten Subframes in 6-s-
  Schritten), Subframe-Nummer 1–5
* Subframe 1: Wochennummer, Gesundheit, Uhrkorrektur (a_f0, a_f1, a_f2,
  t_oc, T_GD)
* Subframe 2 und 3: Ephemeriden (Bahnelemente) – zusammen mit Subframe 1
  genügen sie zur Berechnung von Satellitenposition und -uhr
* Subframe 4 und 5: 25 Seiten im Wechsel (Almanach, Ionosphäre, UTC …)

Ein vollständiger Satz Subframe 1–3 braucht 18 s – je nach Startpunkt bis
zu 30 s Aufnahme.

Polarität
---------
Der Costas-Diskriminator im Tracking rastet um 180° mehrdeutig ein: Alle
Bits können invertiert sein. Die Präambel löst das auf (10001011 oder
01110100). Die Paritätsprüfung selbst ist unempfindlich dagegen: Das
letzte Paritätsbit des Vorgängerworts (D30*) gibt an, ob die Datenbits
eines Worts invertiert übertragen wurden.

Dekoder und Kodierer (für synthetische Tests) arbeiten mit derselben
Feldtabelle, damit Bitpositionen und Skalierungen an einer Stelle stehen.
"""

from __future__ import annotations

import math
import os
import time as _time
from dataclasses import dataclass, field
from datetime import datetime, timezone
from typing import Dict, List, Optional, Sequence

import numpy as np

from .konstanten import CODES_PRO_BIT

PRAEAMBEL = np.array([1, 0, 0, 0, 1, 0, 1, 1], dtype=np.uint8)
BITS_PRO_WORT = 30
WOERTER = 10
BITS_PRO_SUBFRAME = BITS_PRO_WORT * WOERTER
SUBFRAME_S = 6.0
WOCHE_S = 604800.0
GPS_EPOCHE = datetime(1980, 1, 6, tzinfo=timezone.utc)

MU = 3.986005e14                 # Gravitationsparameter der Erde (WGS-84, GPS) [m³/s²]
OMEGA_E = 7.2921151467e-5        # Erddrehrate [rad/s]
F_REL = -4.442807633e-10         # Relativistische Konstante [s/√m]

# ---------------------------------------------------------------------------
# Feldtabelle: Name -> (Abschnitte [(Wort, erstes Bit, Bitanzahl)], vorzeichenbehaftet,
#                       Skalierung, in Halbkreisen?, Einheit)
# Wort 1–10, Bit 1–24 (Datenbits; 25–30 sind Parität).
# ---------------------------------------------------------------------------
_F = Dict[str, tuple]

FELDER_SF1: _F = {
    "woche_10bit": ([(3, 1, 10)], False, 1, False, ""),
    "l2_code":     ([(3, 11, 2)], False, 1, False, ""),
    "ura_index":   ([(3, 13, 4)], False, 1, False, ""),
    "gesundheit":  ([(3, 17, 6)], False, 1, False, ""),
    "iodc":        ([(3, 23, 2), (8, 1, 8)], False, 1, False, ""),
    "l2_p":        ([(4, 1, 1)], False, 1, False, ""),
    "tgd":         ([(7, 17, 8)], True, 2.0 ** -31, False, "s"),
    "toc":         ([(8, 9, 16)], False, 2.0 ** 4, False, "s"),
    "af2":         ([(9, 1, 8)], True, 2.0 ** -55, False, "s/s²"),
    "af1":         ([(9, 9, 16)], True, 2.0 ** -43, False, "s/s"),
    "af0":         ([(10, 1, 22)], True, 2.0 ** -31, False, "s"),
}
FELDER_SF2: _F = {
    "iode":        ([(3, 1, 8)], False, 1, False, ""),
    "crs":         ([(3, 9, 16)], True, 2.0 ** -5, False, "m"),
    "delta_n":     ([(4, 1, 16)], True, 2.0 ** -43, True, "rad/s"),
    "m0":          ([(4, 17, 8), (5, 1, 24)], True, 2.0 ** -31, True, "rad"),
    "cuc":         ([(6, 1, 16)], True, 2.0 ** -29, False, "rad"),
    "e":           ([(6, 17, 8), (7, 1, 24)], False, 2.0 ** -33, False, ""),
    "cus":         ([(8, 1, 16)], True, 2.0 ** -29, False, "rad"),
    "sqrt_a":      ([(8, 17, 8), (9, 1, 24)], False, 2.0 ** -19, False, "√m"),
    "toe":         ([(10, 1, 16)], False, 2.0 ** 4, False, "s"),
    "fit_flag":    ([(10, 17, 1)], False, 1, False, ""),
    "aodo":        ([(10, 18, 5)], False, 1, False, ""),
}
FELDER_SF3: _F = {
    "cic":         ([(3, 1, 16)], True, 2.0 ** -29, False, "rad"),
    "omega0":      ([(3, 17, 8), (4, 1, 24)], True, 2.0 ** -31, True, "rad"),
    "cis":         ([(5, 1, 16)], True, 2.0 ** -29, False, "rad"),
    "i0":          ([(5, 17, 8), (6, 1, 24)], True, 2.0 ** -31, True, "rad"),
    "crc":         ([(7, 1, 16)], True, 2.0 ** -5, False, "m"),
    "omega":       ([(7, 17, 8), (8, 1, 24)], True, 2.0 ** -31, True, "rad"),
    "omega_dot":   ([(9, 1, 24)], True, 2.0 ** -43, True, "rad/s"),
    "iode":        ([(10, 1, 8)], False, 1, False, ""),
    "idot":        ([(10, 9, 14)], True, 2.0 ** -43, True, "rad/s"),
}
# Subframe 4/5: Kennung der Seite (Data-ID, SV-ID); Seite 18 von Subframe 4 = SV-ID 56
FELDER_SEITE: _F = {
    "data_id":     ([(3, 1, 2)], False, 1, False, ""),
    "sv_id":       ([(3, 3, 6)], False, 1, False, ""),
}
# Ionosphäre (Klobuchar) und UTC – Subframe 4, Seite 18
FELDER_IONO_UTC: _F = {
    "alpha0":      ([(3, 9, 8)], True, 2.0 ** -30, False, "s"),
    "alpha1":      ([(3, 17, 8)], True, 2.0 ** -27, False, "s/Halbkreis"),
    "alpha2":      ([(4, 1, 8)], True, 2.0 ** -24, False, "s/Halbkreis²"),
    "alpha3":      ([(4, 9, 8)], True, 2.0 ** -24, False, "s/Halbkreis³"),
    "beta0":       ([(4, 17, 8)], True, 2.0 ** 11, False, "s"),
    "beta1":       ([(5, 1, 8)], True, 2.0 ** 14, False, "s/Halbkreis"),
    "beta2":       ([(5, 9, 8)], True, 2.0 ** 16, False, "s/Halbkreis²"),
    "beta3":       ([(5, 17, 8)], True, 2.0 ** 16, False, "s/Halbkreis³"),
    "a1":          ([(6, 1, 24)], True, 2.0 ** -50, False, "s/s"),
    "a0":          ([(7, 1, 24), (8, 1, 8)], True, 2.0 ** -30, False, "s"),
    "tot":         ([(8, 9, 8)], False, 2.0 ** 12, False, "s"),
    "wnt":         ([(8, 17, 8)], False, 1, False, ""),
    "dt_ls":       ([(9, 1, 8)], True, 1, False, "s"),
    "wn_lsf":      ([(9, 9, 8)], False, 1, False, ""),
    "dn":          ([(9, 17, 8)], False, 1, False, ""),
    "dt_lsf":      ([(10, 1, 8)], True, 1, False, "s"),
}
SV_ID_IONO = 56
FELDER_SF = {1: FELDER_SF1, 2: FELDER_SF2, 3: FELDER_SF3}

# Bitlisten der Paritätsgleichungen (IS-GPS-200, Tabelle 20-XIV), d1…d24
_PARITAET = (
    (29, (1, 2, 3, 5, 6, 10, 11, 12, 13, 14, 17, 18, 20, 23)),
    (30, (2, 3, 4, 6, 7, 11, 12, 13, 14, 15, 18, 19, 21, 24)),
    (29, (1, 3, 4, 5, 7, 8, 12, 13, 14, 15, 16, 19, 20, 22)),
    (30, (2, 4, 5, 6, 8, 9, 13, 14, 15, 16, 17, 20, 21, 23)),
    (30, (1, 3, 5, 6, 7, 9, 10, 14, 15, 16, 17, 18, 21, 22, 24)),
    (29, (3, 5, 6, 8, 9, 10, 11, 13, 15, 19, 22, 23, 24)),
)


# ---------------------------------------------------------------------------
# Parität
# ---------------------------------------------------------------------------
def paritaet_bits(d: Sequence[int], d29s: int, d30s: int) -> np.ndarray:
    """Die 6 Paritätsbits D25…D30 zu den Quelldatenbits d1…d24."""
    d = np.asarray(d, dtype=np.uint8)
    out = np.zeros(6, dtype=np.uint8)
    for j, (stern, idx) in enumerate(_PARITAET):
        v = d29s if stern == 29 else d30s
        for i in idx:
            v ^= int(d[i - 1])
        out[j] = v
    return out


def pruefe_wort(wort: Sequence[int], d29s: int, d30s: int):
    """Prüft ein 30-Bit-Wort. Rückgabe (Parität ok, Quelldatenbits d1…d24).

    Die übertragenen Bits D1…D24 sind die Datenbits d1…d24, invertiert,
    wenn das letzte Bit des Vorgängerworts (D30*) gesetzt ist.
    """
    w = np.asarray(wort, dtype=np.uint8)
    d = w[:24] ^ np.uint8(d30s)
    return bool(np.array_equal(paritaet_bits(d, d29s, d30s), w[24:30])), d


def kodiere_wort(d: Sequence[int], d29s: int, d30s: int, loese_t: bool = False) -> np.ndarray:
    """Erzeugt ein 30-Bit-Wort aus 24 Datenbits.

    loese_t: Die Bits 23/24 so wählen, dass D29 = D30 = 0 wird (Wörter 2 und 10).
    """
    d = np.array(d, dtype=np.uint8)
    if loese_t:
        for b23 in (0, 1):
            for b24 in (0, 1):
                d[22], d[23] = b23, b24
                p = paritaet_bits(d, d29s, d30s)
                if p[4] == 0 and p[5] == 0:
                    return np.concatenate([d ^ np.uint8(d30s), p])
        raise RuntimeError("t-Bits nicht lösbar")  # kann nicht auftreten
    return np.concatenate([d ^ np.uint8(d30s), paritaet_bits(d, d29s, d30s)])


# ---------------------------------------------------------------------------
# Felder lesen und schreiben
# ---------------------------------------------------------------------------
def _bits_zu_int(bits) -> int:
    v = 0
    for b in bits:
        v = (v << 1) | int(b)
    return v


def lies_felder(daten: np.ndarray, tabelle: _F, gueltig: Optional[Sequence[bool]] = None) -> dict:
    """Liest Felder aus den Datenbits eines Subframes (Form 10×24) in SI-Einheiten.

    gueltig: je Wort, ob es vorhanden ist und die Parität stimmt; Felder aus
    ungültigen Wörtern werden ausgelassen.
    """
    out = {}
    for name, (abschnitte, vz, skala, halbkreis, _einheit) in tabelle.items():
        if gueltig is not None and not all(w <= len(gueltig) and gueltig[w - 1]
                                           for w, _, _ in abschnitte):
            continue
        bits = np.concatenate([daten[w - 1, b - 1:b - 1 + n] for w, b, n in abschnitte])
        v = _bits_zu_int(bits)
        if vz and bits[0]:
            v -= 1 << len(bits)
        wert = v * skala
        if halbkreis:
            wert *= math.pi
        out[name] = int(wert) if (skala == 1 and not halbkreis) else float(wert)
    return out


def schreibe_felder(daten: np.ndarray, werte: dict, tabelle: _F) -> None:
    """Gegenstück zu lies_felder (für den Kodierer): Werte runden und eintragen."""
    for name, (abschnitte, vz, skala, halbkreis, _einheit) in tabelle.items():
        if name not in werte:
            continue
        wert = float(werte[name])
        if halbkreis:
            wert /= math.pi
        n_ges = sum(n for _, _, n in abschnitte)
        v = int(round(wert / skala))
        lo, hi = (-(1 << (n_ges - 1)), (1 << (n_ges - 1)) - 1) if vz else (0, (1 << n_ges) - 1)
        if not lo <= v <= hi:
            raise ValueError(f"{name}={werte[name]} passt nicht in {n_ges} Bit")
        v &= (1 << n_ges) - 1
        bits = [(v >> (n_ges - 1 - i)) & 1 for i in range(n_ges)]
        pos = 0
        for w, b, n in abschnitte:
            daten[w - 1, b - 1:b - 1 + n] = bits[pos:pos + n]
            pos += n


# ---------------------------------------------------------------------------
# Bits aus dem Tracking
# ---------------------------------------------------------------------------
@dataclass
class Bitstrom:
    """Navigationsbits eines Kanals."""
    prn: int
    weich: np.ndarray          # Summe Prompt-I über 20 Codeperioden (Vorzeichen = Bit)
    sample: np.ndarray         # Sample, an dem die erste Codeperiode des Bits beginnt
    periode: np.ndarray        # Index dieser Codeperiode in der Spur
    gueltig: np.ndarray        # alle 20 Perioden im PLL-Betrieb

    @property
    def hart(self) -> np.ndarray:
        return (self.weich > 0).astype(np.uint8)

    def __len__(self):
        return len(self.weich)


def bits_aus_spur(sp) -> Bitstrom:
    """Fasst Prompt-I einer Tracking-Spur zu Navigationsbits (20 ms) zusammen.

    Es werden nur Bits im PLL-Betrieb gebildet; davor dreht die Phase noch.
    """
    from .tracking import MODUS_PLL
    d = sp.daten
    n = len(d["ip"])
    if sp.bitgrenze is None or n < CODES_PRO_BIT:
        leer = np.zeros(0)
        return Bitstrom(sp.prn, leer, leer, leer.astype(np.int64), leer.astype(bool))
    pll = d["modus"] == MODUS_PLL
    erste = int(np.argmax(pll)) if pll.any() else n
    k0 = erste + ((sp.bitgrenze - erste) % CODES_PRO_BIT)
    nb = (n - k0) // CODES_PRO_BIT
    sl = slice(k0, k0 + nb * CODES_PRO_BIT)
    ip = d["ip"][sl].astype(np.float64).reshape(nb, CODES_PRO_BIT)
    ok = pll[sl].reshape(nb, CODES_PRO_BIT).all(axis=1)
    per = k0 + CODES_PRO_BIT * np.arange(nb)
    return Bitstrom(sp.prn, ip.sum(axis=1), d["sample"][per].astype(np.float64), per, ok)


# ---------------------------------------------------------------------------
# Subframes suchen und dekodieren
# ---------------------------------------------------------------------------
@dataclass
class Subframe:
    prn: int
    bit: int                       # Index des ersten Präambel-Bits im Bitstrom
    sample: float                  # Sample, an dem dieses Bit (Codeperiode) beginnt
    invertiert: bool               # Bits waren invertiert (Costas-Mehrdeutigkeit)
    id: int                        # Subframe-Nummer 1–5 (0 = unbekannt)
    tow_zaehler: int               # TOW-Zähler aus dem HOW (Beginn des NÄCHSTEN Subframes / 6 s)
    paritaet: List[bool]           # Paritätsergebnis je Wort (nur vorhandene Wörter)
    vollstaendig: bool             # alle 10 Wörter empfangen
    felder: dict = field(default_factory=dict)
    tlm: int = 0
    alarm: int = 0
    anti_spoofing: int = 0

    @property
    def tow_s(self) -> float:
        """GPS-Sendezeit (Sekunde der Woche) am Beginn dieses Subframes."""
        return (self.tow_zaehler * SUBFRAME_S - SUBFRAME_S) % WOCHE_S

    @property
    def ok(self) -> bool:
        return self.vollstaendig and all(self.paritaet)

    def als_dict(self) -> dict:
        return {
            "id": self.id, "bit": self.bit, "sample": round(self.sample, 3),
            "tow_s": self.tow_s, "tow_zaehler": self.tow_zaehler,
            "invertiert": self.invertiert, "vollstaendig": self.vollstaendig,
            "paritaet": self.paritaet, "tlm": self.tlm, "alarm": self.alarm,
            "anti_spoofing": self.anti_spoofing, "felder": self.felder,
        }


def _dekodiere_ab(x: np.ndarray, p: int, prn: int, invertiert: bool, strom: Bitstrom,
                  streng: bool = True) -> Optional[Subframe]:
    """Dekodiert einen Subframe ab Bit p (x = polaritätskorrigierte Bits).

    streng: TLM (mit Präambel) und HOW müssen stimmen. Sonst genügt das
    HOW – für Subframes, deren Lage aus dem 300-Bit-Raster bekannt ist.
    """
    n_w = min(WOERTER, (len(x) - p) // BITS_PRO_WORT)
    if p < 0 or n_w < 2:
        return None
    d29s, d30s = (int(x[p - 2]), int(x[p - 1])) if p >= 2 else (0, 0)
    daten = np.zeros((WOERTER, 24), dtype=np.uint8)
    par = []
    for w in range(n_w):
        wort = x[p + w * BITS_PRO_WORT:p + (w + 1) * BITS_PRO_WORT]
        ok, d = pruefe_wort(wort, d29s, d30s)
        par.append(ok)
        daten[w] = d
        d29s, d30s = int(wort[28]), int(wort[29])
    if not par[1]:
        return None
    if streng and not (par[0] and np.array_equal(daten[0, :8], PRAEAMBEL)):
        return None
    sf_id = _bits_zu_int(daten[1, 19:22])
    if not 1 <= sf_id <= 5:
        return None
    sf = Subframe(prn=prn, bit=p, sample=float(strom.sample[p]), invertiert=invertiert,
                  id=sf_id, tow_zaehler=_bits_zu_int(daten[1, :17]), paritaet=par,
                  vollstaendig=n_w == WOERTER,
                  tlm=_bits_zu_int(daten[0, 8:22]) if par[0] else 0,
                  alarm=int(daten[1, 17]), anti_spoofing=int(daten[1, 18]))
    if sf_id in FELDER_SF:
        sf.felder = lies_felder(daten, FELDER_SF[sf_id], par)
    else:
        sf.felder = lies_felder(daten, FELDER_SEITE, par)
        if sf_id == 4 and sf.felder.get("sv_id") == SV_ID_IONO:
            sf.felder.update(lies_felder(daten, FELDER_IONO_UTC, par))
    return sf


def finde_subframes(strom: Bitstrom) -> List[Subframe]:
    """Sucht Präambeln (beide Polaritäten) und dekodiert die Subframes.

    Ein Treffer zählt nur, wenn TLM- und HOW-Wort die Paritätsprüfung
    bestehen und die Subframe-Nummer gültig ist – die Präambel allein
    kommt in zufälligen Daten etwa alle 128 Bit vor. Steht das Raster
    fest, werden Subframes mit gestörter Präambel (z. B. ein Bitfehler
    direkt nach dem Einrasten) über ihr HOW-Wort nachgeholt, wenn
    Nummer und TOW zum Nachbarn passen.
    """
    h = strom.hart
    n = len(h)
    gefunden: Dict[int, Subframe] = {}
    p = 0
    while p + 2 * BITS_PRO_WORT <= n:
        fenster = h[p:p + 8]
        treffer = None
        for inv in (False, True):
            if np.array_equal(fenster ^ np.uint8(inv), PRAEAMBEL) and strom.gueltig[p]:
                treffer = _dekodiere_ab(h ^ np.uint8(inv), p, strom.prn, inv, strom)
                if treffer is not None:
                    break
        if treffer is not None:
            gefunden[p] = treffer
            p += BITS_PRO_SUBFRAME
        else:
            p += 1
    # Raster vor und zurück fortsetzen
    neu = True
    while neu:
        neu = False
        for p0, sf in sorted(gefunden.items()):
            for schritt in (-1, 1):
                q = p0 + schritt * BITS_PRO_SUBFRAME
                if q in gefunden or q < 0 or q + 2 * BITS_PRO_WORT > n:
                    continue
                kand = _dekodiere_ab(h ^ np.uint8(sf.invertiert), q, strom.prn, sf.invertiert,
                                     strom, streng=False)
                if kand is None:
                    continue
                if kand.id == (sf.id - 1 + schritt) % 5 + 1 and \
                        kand.tow_zaehler == (sf.tow_zaehler + schritt) % 100800:
                    gefunden[q] = kand
                    neu = True
    return [gefunden[k] for k in sorted(gefunden)]


# ---------------------------------------------------------------------------
# Ephemeriden und Uhr
# ---------------------------------------------------------------------------
def volle_woche(woche_10bit: int, referenz: Optional[float] = None) -> int:
    """Löst den 1024-Wochen-Überlauf mit Hilfe eines Referenzzeitpunkts (Unix-Zeit)."""
    if referenz is None:
        referenz = _time.time()
    ref_woche = (referenz - GPS_EPOCHE.timestamp()) / WOCHE_S
    k = round((ref_woche - woche_10bit) / 1024)
    return int(woche_10bit + 1024 * k)


def _zeitdiff(t: float, t_ref: float) -> float:
    """t − t_ref mit Korrektur über den Wochenwechsel."""
    d = t - t_ref
    if d > WOCHE_S / 2:
        d -= WOCHE_S
    elif d < -WOCHE_S / 2:
        d += WOCHE_S
    return d


def exzentrische_anomalie(eph: dict, t: float) -> float:
    """Löst die Kepler-Gleichung M = E − e·sin E zur Sendezeit t [s der Woche]."""
    a = eph["sqrt_a"] ** 2
    n = math.sqrt(MU / a ** 3) + eph["delta_n"]
    m = eph["m0"] + n * _zeitdiff(t, eph["toe"])
    e = m
    for _ in range(20):
        neu = m + eph["e"] * math.sin(e)
        if abs(neu - e) < 1e-13:
            return neu
        e = neu
    return e


def uhrkorrektur(eph: dict, t: float, mit_tgd: bool = True) -> float:
    """Uhrfehler des Satelliten Δt_SV [s] zur Sendezeit t (Sekunde der Woche).

    Δt_SV = a_f0 + a_f1·Δt + a_f2·Δt² + Δt_r − T_GD
    mit dem relativistischen Anteil Δt_r = F·e·√A·sin E (Bahnexzentrizität).
    Die GPS-Systemzeit ist t_GPS = t_SV − Δt_SV.
    """
    dt = _zeitdiff(t, eph["toc"])
    d = eph["af0"] + eph["af1"] * dt + eph["af2"] * dt * dt
    d += F_REL * eph["e"] * eph["sqrt_a"] * math.sin(exzentrische_anomalie(eph, t))
    if mit_tgd:
        d -= eph["tgd"]
    return d


@dataclass
class NavKanal:
    """Ergebnis der Stufe 3 für einen Satelliten."""
    prn: int
    strom: Bitstrom
    subframes: List[Subframe]
    ephemeride: Optional[dict] = None
    iono_utc: Optional[dict] = None
    woche: Optional[int] = None
    hinweis: str = ""

    @property
    def paritaetsfehler(self) -> int:
        return sum(not p for sf in self.subframes for p in sf.paritaet)

    @property
    def woerter(self) -> int:
        return sum(len(sf.paritaet) for sf in self.subframes)

    def zeitmarke(self) -> Optional[dict]:
        """Erster gültiger Subframe: Sample ↔ GPS-Sendezeit (Grundlage für Stufe 4)."""
        for sf in self.subframes:
            if sf.paritaet[1]:
                return {"sample": sf.sample, "tow_s": sf.tow_s, "bit": sf.bit,
                        "periode": int(self.strom.periode[sf.bit])}
        return None

    def als_dict(self) -> dict:
        return {
            "prn": self.prn,
            "bits": len(self.strom),
            "subframes": [sf.als_dict() for sf in self.subframes],
            "woerter": self.woerter,
            "paritaetsfehler": self.paritaetsfehler,
            "woche": self.woche,
            "zeitmarke": self.zeitmarke(),
            "ephemeride": self.ephemeride,
            "iono_utc": self.iono_utc,
            "hinweis": self.hinweis,
        }


def stelle_ephemeride_zusammen(subframes: Sequence[Subframe]) -> Optional[dict]:
    """Neuester zusammenpassender Satz aus Subframe 1, 2 und 3 (IODC = IODE)."""
    sf1 = [s for s in subframes if s.ok and s.id == 1]
    sf2 = [s for s in subframes if s.ok and s.id == 2]
    sf3 = [s for s in subframes if s.ok and s.id == 3]
    for a in reversed(sf1):
        for b in reversed(sf2):
            for c in reversed(sf3):
                iod = a.felder["iodc"] & 0xFF
                if b.felder["iode"] == iod and c.felder["iode"] == iod:
                    e = {}
                    e.update(a.felder)
                    e.update(b.felder)
                    e.update(c.felder)
                    return e
    return None


def dekodiere_kanal(sp, referenz: Optional[float] = None) -> NavKanal:
    """Komplette Stufe 3 für eine Tracking-Spur."""
    strom = bits_aus_spur(sp)
    sfs = finde_subframes(strom)
    k = NavKanal(prn=sp.prn, strom=strom, subframes=sfs)
    sf1 = [s for s in sfs if s.id == 1 and "woche_10bit" in s.felder]
    if sf1:
        k.woche = volle_woche(sf1[-1].felder["woche_10bit"], referenz)
    k.ephemeride = stelle_ephemeride_zusammen(sfs)
    if k.ephemeride is not None:
        k.ephemeride["woche"] = k.woche
    for s in sfs:
        if s.ok and s.id == 4 and "dt_lsf" in s.felder:
            k.iono_utc = {key: v for key, v in s.felder.items() if key in FELDER_IONO_UTC}
    if strom.weich.size == 0:
        k.hinweis = "keine Bits (kein PLL-Betrieb oder keine Bitgrenze)"
    elif not sfs:
        k.hinweis = (f"keine Präambel mit gültiger Parität in {len(strom)} Bits "
                     f"({len(strom) / 50:.1f} s)")
    elif k.ephemeride is None:
        fehlt = sorted({1, 2, 3} - {s.id for s in sfs if s.ok})
        k.hinweis = ("Ephemeride unvollständig, es fehlt Subframe " + ", ".join(map(str, fehlt))
                     if fehlt else "Ephemeride: IODE/IODC passen nicht zusammen")
    else:
        k.hinweis = "Ephemeride vollständig"
    # Folgekontrolle: TOW muss je Subframe um 1 wachsen
    for a, b in zip(sfs, sfs[1:]):
        if b.bit - a.bit == BITS_PRO_SUBFRAME and b.tow_zaehler != a.tow_zaehler + 1 \
                and not (a.tow_zaehler == 100799 and b.tow_zaehler == 0):
            k.hinweis += f"; TOW-Sprung {a.tow_zaehler}→{b.tow_zaehler}"
    return k


def dekodiere(spuren: Sequence, referenz: Optional[float] = None) -> List[NavKanal]:
    return [dekodiere_kanal(sp, referenz) for sp in spuren]


def referenz_aus_datei(path: Optional[str]) -> float:
    """Zeitpunkt der Aufnahme ≈ Änderungszeit der Datei (für den Wochenüberlauf)."""
    try:
        return os.path.getmtime(path) if path else _time.time()
    except OSError:
        return _time.time()


def gps_zeit_text(woche: Optional[int], tow_s: float) -> str:
    """GPS-Zeit als lesbares Datum (ohne Schaltsekunden-Korrektur = GPS-Zeit)."""
    if woche is None:
        tage = int(tow_s // 86400)
        rest = tow_s - 86400 * tage
        wt = ["So", "Mo", "Di", "Mi", "Do", "Fr", "Sa"][tage % 7]
        return f"{wt} {int(rest // 3600):02d}:{int(rest % 3600 // 60):02d}:{rest % 60:06.3f} (Woche ?)"
    ts = GPS_EPOCHE.timestamp() + woche * WOCHE_S + tow_s
    return datetime.fromtimestamp(ts, tz=timezone.utc).strftime("%Y-%m-%d %H:%M:%S GPS")


def ergebnis_dict(kanaele: Sequence[NavKanal], quelle: str = "") -> dict:
    return {
        "stufe": "navigation",
        "quelle": quelle,
        "kanaele": [k.als_dict() for k in kanaele],
    }


# ---------------------------------------------------------------------------
# Kodierer: Navigationsnachricht für synthetische Signale
# ---------------------------------------------------------------------------
def toe_fuer(tow_s: float) -> float:
    """Bezugszeit t_oe der Beispiel-Ephemeriden: nächste volle 2-Stunden-Marke."""
    return (math.floor(tow_s / 7200) * 7200 + 7200) % WOCHE_S


def beispiel_ephemeride(prn: int, toe: float, woche: int) -> dict:
    """Plausible, reproduzierbare Bahn- und Uhrparameter für einen Satelliten."""
    r = np.random.default_rng(1000 + prn)
    iod = int(r.integers(0, 256))
    return {
        "woche_10bit": woche % 1024, "l2_code": 1, "ura_index": 0, "gesundheit": 0,
        "iodc": iod, "l2_p": 0,
        "tgd": float(r.uniform(-1e-8, 1e-8)), "toc": toe,
        "af2": 0.0, "af1": float(r.uniform(-1e-11, 1e-11)), "af0": float(r.uniform(-5e-4, 5e-4)),
        "iode": iod, "crs": float(r.uniform(-100, 100)), "delta_n": float(r.uniform(3e-9, 5e-9)),
        "m0": float(r.uniform(-math.pi, math.pi)), "cuc": float(r.uniform(-5e-6, 5e-6)),
        "e": float(r.uniform(0.001, 0.02)), "cus": float(r.uniform(-5e-6, 1e-5)),
        "sqrt_a": float(r.uniform(5153.5, 5153.8)), "toe": toe, "fit_flag": 0, "aodo": 0,
        "cic": float(r.uniform(-2e-7, 2e-7)), "omega0": float(r.uniform(-math.pi, math.pi)),
        "cis": float(r.uniform(-2e-7, 2e-7)), "i0": float(r.uniform(0.94, 0.98)),
        "crc": float(r.uniform(150, 300)), "omega": float(r.uniform(-math.pi, math.pi)),
        "omega_dot": float(r.uniform(-8.5e-9, -7.5e-9)), "idot": float(r.uniform(-5e-10, 5e-10)),
    }


BEISPIEL_IONO_UTC = {
    "alpha0": 1.0244548320770e-08, "alpha1": 1.4901161193848e-08,
    "alpha2": -5.9604644775391e-08, "alpha3": -5.9604644775391e-08,
    "beta0": 86016.0, "beta1": 98304.0, "beta2": -65536.0, "beta3": -327680.0,
    "a1": 0.0, "a0": 0.0, "tot": 61440.0, "wnt": 0, "dt_ls": 18, "wn_lsf": 137,
    "dn": 7, "dt_lsf": 18,
}


def kodiere_subframe(sf_id: int, tow_zaehler: int, werte: dict, d29s: int = 0, d30s: int = 0,
                     tlm: int = 0, fuellung: Optional[np.ndarray] = None) -> np.ndarray:
    """Ein Subframe (300 Bit, 0/1). tow_zaehler = TOW des NÄCHSTEN Subframes / 6 s.

    fuellung: Datenbits (10×24) für alle nicht belegten Felder, z. B. als
    Ersatz für Almanachdaten.
    """
    daten = np.zeros((WOERTER, 24), dtype=np.uint8)
    if fuellung is not None:
        daten[:] = fuellung
    daten[0, :8] = PRAEAMBEL
    daten[0, 8:22] = [(tlm >> (13 - i)) & 1 for i in range(14)]
    daten[1, :17] = [(tow_zaehler >> (16 - i)) & 1 for i in range(17)]
    daten[1, 19:22] = [(sf_id >> (2 - i)) & 1 for i in range(3)]
    if sf_id in FELDER_SF:
        schreibe_felder(daten, werte, FELDER_SF[sf_id])
    else:
        schreibe_felder(daten, werte, FELDER_SEITE)
        if sf_id == 4 and werte.get("sv_id") == SV_ID_IONO:
            schreibe_felder(daten, werte, FELDER_IONO_UTC)
    bits = []
    for w in range(WOERTER):
        wort = kodiere_wort(daten[w], d29s, d30s, loese_t=w in (1, 9))
        bits.append(wort)
        d29s, d30s = int(wort[28]), int(wort[29])
    return np.concatenate(bits)


def kodiere_nachricht(prn: int, tow_start_s: float, n_bits: int, woche: int,
                      eph: Optional[dict] = None, iono_utc: Optional[dict] = None) -> np.ndarray:
    """Bitfolge (0/1) der Navigationsnachricht ab Sendezeit tow_start_s (Vielfaches von 20 ms).

    Subframe 4 trägt vereinfacht immer Seite 18 (Ionosphäre/UTC), Subframe 5
    eine Almanachseite mit Zufallsinhalt. (Wichtig für das Tracking: Lange
    Nullfolgen ohne Bitwechsel erschweren die Bitsynchronisation.)
    """
    erstes_sf = int(math.floor(tow_start_s / SUBFRAME_S))
    vor = int(round((tow_start_s - erstes_sf * SUBFRAME_S) * 50))
    anzahl = int(math.ceil((vor + n_bits) / BITS_PRO_SUBFRAME)) + 1
    if eph is None:
        eph = beispiel_ephemeride(prn, toe_fuer(tow_start_s), woche)
    iono = dict(BEISPIEL_IONO_UTC if iono_utc is None else iono_utc, sv_id=SV_ID_IONO, data_id=1)
    teile = []
    d29s = d30s = 0
    for j in range(anzahl):
        sf_nr = erstes_sf + j
        sf_id = sf_nr % 5 + 1
        werte = eph if sf_id <= 3 else (iono if sf_id == 4 else
                                         {"data_id": 1, "sv_id": sf_nr // 5 % 24 + 1})
        fuell = np.random.default_rng([prn, sf_nr]).integers(0, 2, (WOERTER, 24)).astype(np.uint8)
        fuell[:2] = 0
        b = kodiere_subframe(sf_id, (sf_nr + 1) % 100800, werte, d29s, d30s, fuellung=fuell)
        teile.append(b)
        d29s, d30s = int(b[-2]), int(b[-1])
    return np.concatenate(teile)[vor:vor + n_bits]
