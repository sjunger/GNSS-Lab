"""Stufe 6A: Wächter gegen Störungen (Jamming) und Täuschung (Spoofing).

Der Wächter bewertet laufend, ob das Empfangene zu echten GPS-Signalen passt.
Jede Prüfung hat eine Stufe: 0 = unauffällig, 1 = auffällig, 2 = Alarm.

Störung (Jamming) – jemand überdeckt die schwachen GPS-Signale:
  * pegel      Gesamtpegel steigt gegenüber dem Anfang (breitbandiger Störer)
  * spektrum   neue schmale Linie im Spektrum (Dauerträger, Wobbler)
  * cn0_abfall C/N0 aller Satelliten fällt gleichzeitig
  * verluste   mehrere Satelliten innerhalb kurzer Zeit verloren

Täuschung (Spoofing) – jemand sendet gefälschte GPS-Signale:
  * spitzen    zweite Korrelationsspitze bei derselben PRN (echtes und
               falsches Signal gleichzeitig)
  * cn0_muster C/N0 unnatürlich hoch oder bei allen Satelliten gleich
               (ein Sender, eine Antenne)
  * position   Position liegt weit vom Bezugsort
  * sprung     Position springt
  * uhr        Sprung im Uhrfehler des Empfängers
  * doppler    gemessene Doppler passen nicht zu Bahn und Position
  * zeit       GPS-Zeit weicht von der Rechneruhr ab
  * bahndaten  empfangene Ephemeride widerspricht dem Zwischenspeicher oder
               ist physikalisch unmöglich

Keine einzelne Prüfung beweist etwas: Abschattung senkt C/N0, Mehrwege
verschieben die Position. Erst mehrere auffällige Prüfungen ergeben ein Bild.

Für Tests erzeugte Stör- und Spoofing-Signale (signalgen) gibt es nur als
Datei. Sie werden niemals ausgesendet.
"""

from __future__ import annotations

import math
from collections import deque
from dataclasses import dataclass, field
from typing import Callable, Dict, List, Optional, Sequence

import numpy as np

STUFEN = ("unauffällig", "auffällig", "Alarm")
STOERUNG, SPOOFING = "Störung", "Spoofing"

# Schlüssel, Anzeigename, Art
PRUEFUNGEN = (
    ("pegel", "Pegel", STOERUNG),
    ("spektrum", "Spektrum", STOERUNG),
    ("cn0_abfall", "C/N0 gemeinsam", STOERUNG),
    ("verluste", "Satellitenverluste", STOERUNG),
    ("spitzen", "Doppelte Spitzen", SPOOFING),
    ("cn0_muster", "C/N0-Muster", SPOOFING),
    ("position", "Abstand Bezugsort", SPOOFING),
    ("sprung", "Positionssprung", SPOOFING),
    ("uhr", "Empfängeruhr", SPOOFING),
    ("doppler", "Doppler/Bahn", SPOOFING),
    ("zeit", "Zeit/Rechneruhr", SPOOFING),
    ("bahndaten", "Bahndaten", SPOOFING),
)

R_BAHN_M = 26_560e3            # Bahnradius der GPS-Satelliten

# Diese Spoofing-Prüfungen schlagen auch an, wenn ein Störer die Messungen
# verfälscht. Werden sie erst nach Beginn einer Störung auffällig, gelten sie
# als deren Folge.
FOLGEN = ("sprung", "uhr", "doppler", "cn0_muster")


@dataclass
class WaechterParameter:
    anlauf_s: float = 10.0          # Bezugswerte für Pegel und Spektrum
    halte_s: float = 10.0           # Stufe erst nach … s ohne Befund senken
    fft: int = 4096
    bloecke: int = 32               # gemittelte FFTs je Spektrum
    pegel_db: Sequence[float] = (3.0, 6.0)        # Anstieg: auffällig, Alarm
    linie_db: Sequence[float] = (10.0, 20.0)      # neue Linie über dem Bezug
    linie_absolut_db: float = 25.0                # Linie über dem Median (auch ohne Bezug)
    cn0_abfall_db: Sequence[float] = (4.0, 8.0)
    verluste: int = 3               # so viele Verluste …
    verluste_s: float = 15.0        # … innerhalb dieser Zeit
    cn0_max: float = 53.0           # stärker empfängt man GPS am Boden nicht
    cn0_gleich_db: float = 0.5      # Streuung darunter: verdächtig gleich …
    cn0_gleich_ab: float = 40.0     # … bei starken Signalen (im Mittel ab … dB-Hz)
    spitzen_alle_s: float = 30.0
    spitzen_ms: int = 40
    spitze_z: float = 9.0           # Signifikanz einer zweiten Spitze
    spitze_alarm_db: float = 6.0    # zweite Spitze höchstens so viel schwächer: Alarm
    sprung_m: float = 300.0
    bezug_km: Sequence[float] = (10.0, 50.0)
    uhr_sprung_m: Sequence[float] = (1000.0, 10000.0)
    doppler_hz: Sequence[float] = (30.0, 80.0)
    zeit_s: Sequence[float] = (5.0, 30.0)
    bahn_m: Sequence[float] = (200.0, 5000.0)


@dataclass
class Pruefung:
    schluessel: str
    name: str
    art: str
    stufe: int = 0
    text: str = "–"
    max_stufe: int = 0
    max_text: str = ""
    seit: Optional[float] = None    # Zeitpunkt der letzten Erhöhung
    _zuletzt_hoch: float = -1e9
    aktiv: bool = False             # schon einmal ausgewertet?

    def als_dict(self) -> dict:
        return {"schluessel": self.schluessel, "name": self.name, "art": self.art,
                "stufe": self.stufe, "stufe_text": STUFEN[self.stufe], "text": self.text,
                "max_stufe": self.max_stufe, "max_text": self.max_text, "seit": self.seit,
                "aktiv": self.aktiv}


def _stufe(wert: float, grenzen: Sequence[float]) -> int:
    return 2 if wert >= grenzen[1] else 1 if wert >= grenzen[0] else 0


class Waechter:
    """Sammelt Messwerte des Empfängers und bewertet sie (ohne eigene Signalverarbeitung
    außer dem Spektrum). Zeitangaben t in Sekunden Signalzeit."""

    def __init__(self, fs: float, par: Optional[WaechterParameter] = None,
                 vollaussteuerung: float = 128.0, bezug_ecef: Optional[np.ndarray] = None,
                 meldung: Optional[Callable[[float, str], None]] = None):
        self.fs = fs
        self.par = par or WaechterParameter()
        self.voll = vollaussteuerung
        self.bezug = None if bezug_ecef is None else np.asarray(bezug_ecef, float)
        self._meldung = meldung
        self.p: Dict[str, Pruefung] = {k: Pruefung(k, n, a) for k, n, a in PRUEFUNGEN}
        self.ereignisse: List[str] = []
        # Spektrum und Pegel
        self.verlauf = {"t": [], "pegel": [], "linie": [], "cn0": [], "abstand": []}
        self._psd_anlauf: List[np.ndarray] = []
        self._pegel_anlauf: List[float] = []
        self.psd_bezug: Optional[np.ndarray] = None
        self.pegel_bezug: Optional[float] = None
        self.psd: Optional[np.ndarray] = None
        self.freq = np.fft.fftshift(np.fft.fftfreq(self.par.fft, 1 / fs))
        # C/N0 je PRN: (t, cn0)
        self._cn0: Dict[int, deque] = {}
        self._verluste: deque = deque(maxlen=64)
        # Lösungen
        self._pos: deque = deque(maxlen=120)        # (t, ecef, uhr_m)
        self._abweichend = 0
        self._uhr_abweichend = 0
        self._n_loes = 0

    # ---- Stufen und Ereignisse ---------------------------------------------
    def _setze(self, t: float, key: str, stufe: int, text: str) -> None:
        p = self.p[key]
        p.aktiv = True
        if stufe > 0:
            p._zuletzt_hoch = t
        if stufe > p.stufe:
            p.seit = t
            if stufe > p.max_stufe:
                p.max_stufe, p.max_text = stufe, text
            p.stufe, p.text = stufe, text
            self._ereignis(t, f"Wächter {STUFEN[stufe]}: {p.name} – {text}")
        elif stufe == p.stufe:
            p.text = text
        elif t - p._zuletzt_hoch >= self.par.halte_s:
            alt = p.stufe
            p.stufe, p.text = stufe, text
            if alt == 2 or stufe == 0:
                self._ereignis(t, f"Wächter: {p.name} wieder {STUFEN[stufe]}")

    def _ereignis(self, t: float, text: str) -> None:
        self.ereignisse.append(f"{t:7.1f} s  {text}")
        if self._meldung:
            self._meldung(t, text)

    # ---- Pegel und Spektrum ------------------------------------------------
    def spektrum(self, t: float, iq: np.ndarray) -> None:
        """iq: einige zehntausend Samples (DC entfernt) aus der jüngsten Vergangenheit."""
        n = self.par.fft
        k = min(self.par.bloecke, iq.size // n)
        if k < 4:
            return
        x = iq[: k * n].reshape(k, n)
        pegel = 10 * math.log10(max(float(np.mean(np.abs(x) ** 2)), 1e-20) / self.voll ** 2)
        psd = np.mean(np.abs(np.fft.fftshift(np.fft.fft(x * np.hanning(n), axis=1), axes=1)) ** 2,
                      axis=0)
        mitte = n // 2
        psd[mitte - 2:mitte + 3] = np.median(psd)          # Rest-DC ausblenden
        self.psd = psd
        if self.pegel_bezug is None:
            self._psd_anlauf.append(psd)
            self._pegel_anlauf.append(pegel)
            if t >= self.par.anlauf_s and len(self._psd_anlauf) >= 3:
                self.psd_bezug = np.median(np.array(self._psd_anlauf), axis=0)
                self.pegel_bezug = float(np.median(self._pegel_anlauf))
                self._psd_anlauf = []
        med = float(np.median(psd))
        k_abs = int(np.argmax(psd))
        linie_abs = 10 * math.log10(psd[k_abs] / med)
        linie_neu, k_neu = 0.0, k_abs
        if self.psd_bezug is not None:
            # Verhältnis zum Bezugsspektrum, gemeinsamer Anstieg (Pegel) abgezogen
            v = psd / self.psd_bezug
            g = np.convolve(v, np.ones(3) / 3, mode="same")     # 3 Bins glätten
            k_neu = int(np.argmax(g))
            linie_neu = 10 * math.log10(g[k_neu] / np.median(v))
        self.verlauf["t"].append(t)
        self.verlauf["pegel"].append(pegel)
        self.verlauf["linie"].append(linie_neu)
        # Pegel
        if self.pegel_bezug is not None:
            d = pegel - self.pegel_bezug
            self._setze(t, "pegel", _stufe(d, self.par.pegel_db),
                        f"{pegel:.1f} dBFS ({d:+.1f} dB gegenüber Anfang)")
        else:
            self.p["pegel"].text = f"{pegel:.1f} dBFS (Bezug wird ermittelt)"
        # Spektrum
        st, text = 0, "keine neuen Linien"
        if linie_neu >= self.par.linie_db[0]:
            st = _stufe(linie_neu, self.par.linie_db)
            text = f"neue Linie bei {self.freq[k_neu] / 1e3:+.1f} kHz, {linie_neu:.0f} dB"
        elif linie_abs >= self.par.linie_absolut_db:
            st = 1
            text = f"starke Linie bei {self.freq[k_abs] / 1e3:+.1f} kHz, {linie_abs:.0f} dB"
        if self.psd_bezug is not None or st:
            self._setze(t, "spektrum", st, text)

    # ---- C/N0 und Verluste -------------------------------------------------
    def kanaele(self, t: float, cn0: Dict[int, float]) -> None:
        """Einmal je Sekunde: aktuelles C/N0 [dB-Hz] je verfolgtem Satelliten."""
        for prn, c in cn0.items():
            if c is not None and math.isfinite(c):
                self._cn0.setdefault(prn, deque(maxlen=180)).append((t, float(c)))
        aktuell = {}
        abfall = []
        for prn in cn0:
            h = self._cn0.get(prn)
            if not h:
                continue
            a = np.array(h)
            jetzt = a[a[:, 0] >= t - 3.0, 1]
            if jetzt.size:
                aktuell[prn] = float(np.median(jetzt))
            vorher = a[(a[:, 0] >= t - 60.0) & (a[:, 0] < t - 10.0), 1]
            if jetzt.size and vorher.size >= 10:
                abfall.append(float(np.median(vorher)) - float(np.median(jetzt)))
        mittel = float(np.mean(list(aktuell.values()))) if aktuell else float("nan")
        self.verlauf["cn0"].append((t, mittel))
        # gemeinsamer Abfall
        if len(abfall) >= 2:
            d = float(np.median(abfall))
            st = _stufe(d, self.par.cn0_abfall_db) if len(abfall) >= 3 else min(
                1, _stufe(d, self.par.cn0_abfall_db))
            if st and self.p["pegel"].stufe:
                text = f"C/N0 im Mittel {d:.1f} dB gefallen, Pegel gestiegen – Störer"
            elif st:
                text = f"C/N0 im Mittel {d:.1f} dB gefallen ({len(abfall)} Satelliten) – " \
                       f"Störer oder Abschattung"
            else:
                text = f"Änderung {-d:+.1f} dB ({len(abfall)} Satelliten)"
            self._setze(t, "cn0_abfall", st, text)
        # Muster
        if len(aktuell) >= 4:
            werte = np.array(list(aktuell.values()))
            hoechst = float(werte.max())
            streu = float(werte.std())
            if hoechst > self.par.cn0_max:
                self._setze(t, "cn0_muster", 1, f"C/N0 bis {hoechst:.0f} dB-Hz – für GPS am "
                                                f"Boden unnatürlich stark")
            elif streu < self.par.cn0_gleich_db and werte.mean() >= self.par.cn0_gleich_ab:
                self._setze(t, "cn0_muster", 1, f"C/N0 aller {len(werte)} Satelliten fast gleich "
                                                f"(Streuung {streu:.1f} dB) – ein Sender?")
            else:
                self._setze(t, "cn0_muster", 0, f"{werte.min():.0f}–{hoechst:.0f} dB-Hz, "
                                                f"Streuung {streu:.1f} dB")
        if not self.p["verluste"].aktiv or self.p["verluste"].stufe:
            n = sum(1 for x in self._verluste if t - x <= self.par.verluste_s)
            self._setze(t, "verluste", 1 if n >= self.par.verluste else 0,
                        f"{n} Satelliten in {self.par.verluste_s:.0f} s verloren"
                        if n >= self.par.verluste else "keine gehäuften Verluste")

    def verlust(self, t: float, prn: int) -> None:
        self._verluste.append(t)
        n = sum(1 for x in self._verluste if t - x <= self.par.verluste_s)
        if n >= self.par.verluste:
            ursache = "Pegel gestiegen – Störer" if self.p["pegel"].stufe else \
                "Pegel unverändert – eher Abschattung"
            self._setze(t, "verluste", 1, f"{n} Satelliten in {self.par.verluste_s:.0f} s "
                                          f"verloren ({ursache})")

    # ---- Korrelationsspitzen -----------------------------------------------
    def spitzen(self, t: float, erg: Sequence[dict]) -> None:
        """Ergebnis von spitzenauftrag(): je PRN Haupt- und Zweitspitze."""
        if not erg:
            return
        schlimm = max(erg, key=lambda e: (e["z2"] >= self.par.spitze_z, -e["abstand_db"]))
        if schlimm["z2"] < self.par.spitze_z:
            self._setze(t, "spitzen", 0, f"je eine Spitze ({len(erg)} PRN geprüft)")
            return
        e = schlimm
        st = 2 if e["abstand_db"] <= self.par.spitze_alarm_db else 1
        text = (f"PRN {e['prn']}: zweite Spitze {e['abstand_db']:.0f} dB schwächer, "
                f"{e['versatz_chips']:+.0f} Chips, {e['doppler2'] - e['doppler1']:+.0f} Hz")
        if not e["verfolgt_staerkste"]:
            text += " – verfolgt wird die schwächere"
        n = sum(1 for x in erg if x["z2"] >= self.par.spitze_z)
        if n > 1:
            text += f" (bei {n} PRN)"
        self._setze(t, "spitzen", st, text)

    # ---- Lösungen ----------------------------------------------------------
    def loesung(self, t: float, lsg, kanaele=None, gps_erwartet: Optional[float] = None) -> None:
        """Neue Positionslösung (position.Loesung). gps_erwartet: GPS-Sekunde der Woche
        laut Rechneruhr für diese Epoche (None = nicht prüfbar)."""
        from . import position as po
        x = np.asarray(lsg.ecef, float)
        self._n_loes += 1
        # Bezugsort
        if self.bezug is not None:
            la, lo, _ = po.ecef_zu_lla(x)
            lb, lob, _ = po.ecef_zu_lla(self.bezug)
            km = po.abstand_m(la, lo, lb, lob) / 1e3
            self.verlauf["abstand"].append((t, km))
            self._setze(t, "position", _stufe(km, self.par.bezug_km),
                        f"{km:.1f} km vom Bezugsort" + (" – unerwartet weit" if
                                                       km >= self.par.bezug_km[0] else ""))
        # Sprung gegenüber den letzten 60 s
        frueher = [(tt, xx, uu) for tt, xx, uu in self._pos if t - 60 <= tt < t - 2]
        if len(frueher) >= 10:
            ref = np.median(np.array([xx for _, xx, _ in frueher]), axis=0)
            d = float(np.linalg.norm(x - ref))
            self._abweichend = self._abweichend + 1 if d > self.par.sprung_m else 0
            if self._abweichend >= 3:
                self._setze(t, "sprung", 2, f"Position um {d:.0f} m versprungen")
            else:
                self._setze(t, "sprung", 0, f"stabil (Abweichung {d:.0f} m)")
            # Uhr: linear vorhersagen
            tt = np.array([a for a, _, _ in frueher])
            uu = np.array([c for _, _, c in frueher])
            k = np.polyfit(tt - t, uu, 1)
            fehler = abs(lsg.uhr_m - k[1])
            sigma = float(np.std(uu - np.polyval(k, tt - t)))
            grenze = max(self.par.uhr_sprung_m[0], 10 * sigma)
            self._uhr_abweichend = self._uhr_abweichend + 1 if fehler > grenze else 0
            if self._uhr_abweichend >= 2:
                st = 2 if fehler >= self.par.uhr_sprung_m[1] else 1
                self._setze(t, "uhr", st, f"Uhrfehler springt um {fehler / 299.792458:.1f} µs "
                                          f"({fehler:.0f} m)")
            else:
                self._setze(t, "uhr", 0, f"gleichmäßig (Drift {k[0] / 299.792458:+.3f} µs/s)")
        self._pos.append((t, x, float(lsg.uhr_m)))
        # Doppler gegen Bahn (alle 5 Lösungen)
        if kanaele and self._n_loes % 5 == 1:
            dk = po.doppler_kontrolle(kanaele, lsg)
            if dk is not None and len(dk["satelliten"]) >= 4:
                s = dk["streuung_hz"]
                self._setze(t, "doppler", _stufe(s, self.par.doppler_hz),
                            f"Streuung {s:.0f} Hz um den Quarzversatz {dk['quarz_ppm']:+.2f} ppm")
        # Zeit gegen Rechneruhr
        if gps_erwartet is not None:
            d = (lsg.t_gps - gps_erwartet + 302400.0) % 604800.0 - 302400.0
            st = _stufe(abs(d), self.par.zeit_s)
            self._setze(t, "zeit", st, f"GPS-Zeit {d:+.1f} s gegenüber der Rechneruhr")

    # ---- Bahndaten ---------------------------------------------------------
    def ephemeride(self, t: float, prn: int, eph: dict, vergleich: Optional[dict] = None) -> None:
        """Neue Ephemeride prüfen: physikalisch plausibel? passt sie zur gespeicherten?"""
        from . import position as po
        r = float(np.linalg.norm(po.satellitenposition(eph, eph["toe"])))
        if abs(r - R_BAHN_M) > 500e3:
            self._setze(t, "bahndaten", 2, f"PRN {prn}: Bahnradius {r / 1e3:.0f} km – unmöglich")
            return
        if vergleich is None:
            if not self.p["bahndaten"].stufe:
                self._setze(t, "bahndaten", 0, f"plausibel (zuletzt PRN {prn})")
            return
        # Satellitenposition aus beiden Datensätzen zur Mitte der Bezugszeiten vergleichen
        tm = eph["toe"]
        d = float(np.linalg.norm(po.satellitenposition(eph, tm)
                                 - po.satellitenposition(vergleich, tm)))
        st = _stufe(d, self.par.bahn_m)
        self._setze(t, "bahndaten", st,
                    f"PRN {prn}: weicht {d:.0f} m vom Zwischenspeicher ab" if st else
                    f"PRN {prn} passt zum Zwischenspeicher ({d:.0f} m)")

    # ---- Gesamtbild --------------------------------------------------------
    def ampel(self) -> dict:
        stoer = max(p.stufe for p in self.p.values() if p.art == STOERUNG)
        beginn = min((p.seit for p in self.p.values()
                      if p.art == STOERUNG and p.stufe and p.seit is not None), default=None)
        folge = {k for k in FOLGEN if beginn is not None and self.p[k].stufe
                 and (self.p[k].seit or 0.0) >= beginn - 2.0}
        spoof = max([p.stufe for k, p in self.p.items() if p.art == SPOOFING and k not in folge]
                    or [0])
        stufe = max(stoer, spoof, 1 if folge else 0)
        if stufe == 0:
            text = "unauffällig"
        else:
            teile = []
            if stoer:
                teile.append("Störung (Jamming)")
            if spoof:
                teile.append("Täuschung (Spoofing)")
            text = (" und ".join(teile)) + (" – Alarm" if stufe == 2 else " – auffällig")
            if folge:
                text += "; Messungen dadurch verfälscht"
        return {"stufe": stufe, "text": text, "stoerung": stoer, "spoofing": spoof,
                "folgen": sorted(folge)}

    def zustand(self) -> dict:
        z = self.ampel()
        z["pruefungen"] = [dict(p.als_dict(), folge=k in z["folgen"]) for k, p in self.p.items()]
        z["ereignisse"] = list(self.ereignisse[-50:])
        z["hoechste"] = max(p.max_stufe for p in self.p.values())
        return z


# ---------------------------------------------------------------------------
# Suche nach doppelten Korrelationsspitzen (läuft im Hintergrundprozess)
# ---------------------------------------------------------------------------
def spitzenauftrag(iq: np.ndarray, start: int, fs: float, kanaele: Sequence[tuple],
                   ms: int = 40, rand_hz: float = 4000.0, schritt_hz: float = 500.0) -> dict:
    """Korrelationsfläche der verfolgten PRNs: gibt es außer dem verfolgten Signal ein
    zweites mit anderer Codephase?

    kanaele: (prn, doppler_hz, code_start_sample_absolut) der verfolgten Satelliten.
    Rückgabe je PRN: Signifikanz z1/z2 von Haupt- und Zweitspitze, Abstand in dB,
    Versatz in Chips und ob der Verfolger der stärkeren Spitze folgt.
    """
    import time
    from .acquisition import korrelation, samples_pro_ms
    from .konstanten import F_CHIP
    t0 = time.time()
    n = samples_pro_ms(fs)
    ms = min(ms, iq.size // n)
    if ms < 5 or not kanaele:
        return {"ergebnis": [], "rechenzeit": 0.0}
    dop = [d for _, d, _ in kanaele]
    dopplers = np.arange(min(dop) - rand_hz, max(dop) + rand_hz + 1, schritt_hz)
    prns = [p for p, _, _ in kanaele]
    roh = korrelation(iq[: ms * n], fs, ms, dopplers, prns, flaechen_prns=prns)
    chips_pro_sample = F_CHIP / fs
    excl = int(math.ceil(1.5 / chips_pro_sample))
    out = []
    for prn, d_verf, cs in kanaele:
        F = roh["flaechen"][prn].astype(np.float64)        # [D, n]
        maske = np.ones(n, dtype=bool)
        cp_verf = (cs - start) % n
        i1 = np.unravel_index(int(np.argmax(F)), F.shape)
        for c in (i1[1], int(round(cp_verf)) % n):
            maske[np.arange(c - excl, c + excl + 1) % n] = False
        rest = F[:, maske]
        mu, sigma = float(rest.mean()), float(rest.std())
        j = np.unravel_index(int(np.argmax(rest)), rest.shape)
        spalten = np.nonzero(maske)[0]
        i2 = (j[0], int(spalten[j[1]]))
        p1, p2 = float(F[i1]), float(F[i2])
        # die zweite Spitze ist "zweite" relativ zur stärkeren der beiden: verfolgte Spalte
        verf_spalte = int(round(cp_verf)) % n
        di_verf = int(np.argmin(np.abs(dopplers - d_verf)))
        abst = abs(((i1[1] - verf_spalte + n / 2) % n) - n / 2)
        verfolgt_staerkste = abst <= excl and abs(i1[0] - di_verf) <= 2
        if not verfolgt_staerkste:
            # Hauptspitze ist nicht die verfolgte: die verfolgte als Vergleich melden
            p2 = float(F[:, max(0, verf_spalte - 1):verf_spalte + 2].max())
            i2 = (di_verf, verf_spalte)
        versatz = ((i2[1] - i1[1] + n / 2) % n - n / 2) * chips_pro_sample
        out.append({
            "prn": int(prn),
            "z1": (p1 - mu) / sigma if sigma > 0 else 0.0,
            "z2": (p2 - mu) / sigma if sigma > 0 else 0.0,
            "abstand_db": 10 * math.log10(max(p1 - mu, 1e-12) / max(p2 - mu, 1e-12)),
            "versatz_chips": float(versatz),
            "doppler1": float(dopplers[i1[0]]), "doppler2": float(dopplers[i2[0]]),
            "verfolgt_staerkste": bool(verfolgt_staerkste),
        })
    return {"ergebnis": out, "rechenzeit": time.time() - t0, "start": start}


# ---------------------------------------------------------------------------
# Hilfen
# ---------------------------------------------------------------------------
def zeit_aus_dateiname(pfad: str) -> Optional[float]:
    """Startzeit aus Namen wie gps_live_20261209_182533.bin (Ortszeit) – sonst None."""
    import os
    import re
    import time
    m = re.search(r"(\d{8})_(\d{6})", os.path.basename(pfad))
    if not m:
        return None
    try:
        return time.mktime(time.strptime(m.group(1) + m.group(2), "%Y%m%d%H%M%S"))
    except ValueError:
        return None


def beispiel_szenario(ort: str, dauer: float, fs: float = 2e6, tow: float = 300626.0,
                      woche: int = 2448, max_sats: int = 6, stoerer: Sequence = (),
                      spoofer: Optional[dict] = None, seed: int = 4, ppm: float = 0.5):
    """Bahnkonsistentes Szenario am Locator `ort`, wahlweise mit Störern und Spoofer.

    spoofer: {"ort": Locator der vorgetäuschten Position, "start_s": 0, "cn0": 48,
              "zeitversatz_s": 0}. Der Spoofer sendet für jede PRN ein eigenes,
    in sich stimmiges Signal – wie ein Simulator mit einer Antenne: alle gleich
    stark, Position und Zeit frei gewählt.
    Ergebnis nur zur Auswertung als Datei – niemals aussenden.
    """
    from . import position as po
    f = po.maidenhead_feld(ort)
    sz, empf = po.szenario_aus_bahnen(f["lat"], f["lon"], 75.0, tow, dauer, fs=fs, woche=woche,
                                      max_sats=max_sats, ppm=ppm, seed=seed)
    sz.stoerer = list(stoerer)
    if spoofer:
        g = po.maidenhead_feld(spoofer["ort"])
        cn0 = float(spoofer.get("cn0", 48.0))
        sp, _ = po.szenario_aus_bahnen(g["lat"], g["lon"], 75.0,
                                       tow + float(spoofer.get("zeitversatz_s", 0.0)), dauer,
                                       fs=fs, woche=woche, max_sats=max_sats, ppm=ppm,
                                       seed=seed + 1, cn0=(cn0, cn0))
        for x in sp.sats:
            x.start_s = float(spoofer.get("start_s", 0.0))
        sz.sats += sp.sats
    return sz, empf
