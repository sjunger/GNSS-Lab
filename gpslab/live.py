"""Stufe 5 – Live-Betrieb: Signal laufend verarbeiten, Position jede Sekunde.

Datenfluss
----------
Quelle (Lese-Thread)  ->  Warteschlange  ->  Ringpuffer  ->  Kanäle (Tracking)
                                                  |               |
                                    Satellitensuche (eigener      Navigationsdaten
                                    Prozess, alle 30 s)           (alle 2 s je Kanal)
                                                                  |
                                                     Position (jede Sekunde)

* Quelle: hackrf_transfer schreibt mit "-r -" auf die Standardausgabe (nur
  Empfang, dieselbe Prüfung wie bei der Aufnahme), oder eine Datei wird in
  Echtzeit bzw. so schnell wie möglich wiedergegeben.
* Ringpuffer: die letzten Sekunden als complex64, absolut indiziert. Fehlen
  Daten (Rechner zu langsam), wird die Lücke mit Nullen gefüllt, damit die
  Zeitachse stimmt.
* Kanäle: tracking.Kanalverfolger mit festem Speicherfenster.
* Satellitensuche: läuft in einem eigenen Prozess, damit das Tracking nicht
  stockt. Ihre Startwerte sind bei der Übernahme schon Sekunden alt und
  werden um ganze Codeperioden vorgerechnet.
* Navigationsdaten: dieselbe Dekodierung wie in Stufe 3 auf dem aktuellen
  Fenster; gefundene Subframes werden je Satellit gesammelt.
* Ephemeriden-Zwischenspeicher: empfangene Bahndaten werden gespeichert und
  beim nächsten Start benutzt (gültig ±2 h um t_oe). Dann genügt für die
  erste Position eine Zeitmarke aus einem HOW-Wort (alle 6 s) statt
  Subframe 1–3 (18–30 s).
"""

from __future__ import annotations

import json
import os
import queue
import subprocess
import sys
import threading
import time
from collections import deque
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor
from concurrent.futures.process import BrokenProcessPool
from dataclasses import dataclass, field
from typing import Callable, Dict, List, Optional, Sequence

import numpy as np

from . import hackrf
from . import navigation as nv
from . import position as po
from . import waechter as wa
from .acquisition import samples_pro_ms
from .iq import get_format
from .konstanten import F_L1, PRNS
from .tracking import (MODUS_PLL, DatenVerloren, KanalStart, Kanalverfolger,
                       TrackParameter)

C = po.C
EPH_GUELTIG_S = 7200.0               # Ephemeride ±2 h um t_oe verwenden


# ---------------------------------------------------------------------------
# Ringpuffer
# ---------------------------------------------------------------------------
class Ringpuffer:
    """Die letzten `sekunden` Samples, absolut indiziert (nur ein Thread greift zu)."""

    def __init__(self, fs: float, sekunden: float = 3.0):
        self.kap = int(fs * sekunden)
        self.buf = np.zeros(self.kap, dtype=np.complex64)
        self.ende = 0                  # absoluter Index hinter dem letzten Sample
        self.luecken = 0               # mit Nullen gefüllte Samples
        self._dc: Optional[complex] = None

    @property
    def anfang(self) -> int:
        return max(0, self.ende - self.kap)

    def schreibe(self, start: int, iq: np.ndarray) -> None:
        if start > self.ende:
            self.luecken += start - self.ende
            self._kopiere(np.zeros(min(start - self.ende, self.kap), dtype=np.complex64),
                          start - self.ende)
        elif start < self.ende:
            iq = iq[self.ende - start:]
        if iq.size == 0:
            return
        # Gleichanteil (DC-Spike des HackRF) laufend abziehen
        dc = complex(iq.mean())
        self._dc = dc if self._dc is None else 0.8 * self._dc + 0.2 * dc
        self._kopiere((iq - np.complex64(self._dc)).astype(np.complex64, copy=False), iq.size)

    def _kopiere(self, iq: np.ndarray, laenge: int) -> None:
        self.ende += laenge - iq.size          # bei überlangen Lücken nur vorrücken
        n = iq.size
        if n > self.kap:
            self.ende += n - self.kap
            iq = iq[-self.kap:]
            n = self.kap
        a = self.ende % self.kap
        e = min(n, self.kap - a)
        self.buf[a:a + e] = iq[:e]
        self.buf[:n - e] = iq[e:]
        self.ende += n

    def get(self, pos: int, n: int) -> np.ndarray:
        if pos < self.anfang or pos + n > self.ende:
            raise DatenVerloren(f"Samples {pos}…{pos + n} nicht im Puffer "
                                f"({self.anfang}…{self.ende})")
        a = pos % self.kap
        if a + n <= self.kap:
            return self.buf[a:a + n]
        return np.concatenate((self.buf[a:], self.buf[:a + n - self.kap]))

    def letzte(self, n: int):
        """Kopie der letzten n Samples. Rückgabe (iq, Startsample)."""
        n = min(n, self.ende - self.anfang)
        start = self.ende - n
        return self.get(start, n).copy(), start


# ---------------------------------------------------------------------------
# Datenquellen
# ---------------------------------------------------------------------------
def roh_zu_iq(roh: np.ndarray, fmt) -> np.ndarray:
    seg = roh.astype(np.float32)
    if fmt.offset:
        seg -= fmt.offset
    iq = np.empty(seg.size // 2, dtype=np.complex64)
    iq.real = seg[0::2]
    iq.imag = seg[1::2]
    return iq


class Quelle:
    """Basis: ein Lese-Thread liefert (Startsample, IQ-Block) in eine Warteschlange.

    blockierend=True wartet, bis Platz ist (Dateiwiedergabe so schnell wie
    möglich). Sonst werden Blöcke bei voller Warteschlange verworfen und als
    Lücke gezählt – wie beim echten Empfänger, der nicht warten kann.
    """
    name = "Quelle"

    def __init__(self, fs: float, fmt: str = "int8", block_s: float = 0.05,
                 puffer_s: float = 2.0, blockierend: bool = False):
        self.fs = fs
        self.fmt = get_format(fmt)
        self.block = max(1000, int(block_s * fs))
        self.q: "queue.Queue" = queue.Queue(maxsize=max(4, int(puffer_s / block_s)))
        self.blockierend = blockierend
        self.gelesen = 0                       # gelieferte + verworfene Samples
        self.verworfen = 0
        self.info: dict = {}
        self.fehler: Optional[str] = None
        self.referenzzeit = time.time()        # für den 1024-Wochen-Überlauf
        self.zeit_verlaesslich = False         # referenzzeit = Zeit des ersten Samples?
        self._stopp = threading.Event()
        self._fertig = threading.Event()
        self._thread: Optional[threading.Thread] = None

    def start(self) -> None:
        self._thread = threading.Thread(target=self._sicher, name=self.name, daemon=True)
        self._thread.start()

    def _sicher(self) -> None:
        try:
            self._lauf()
        except Exception as e:                 # pragma: no cover - wird angezeigt
            self.fehler = f"{type(e).__name__}: {e}"
        finally:
            self._fertig.set()

    def _lauf(self) -> None:
        raise NotImplementedError

    def _liefere(self, iq: np.ndarray) -> None:
        start = self.gelesen
        self.gelesen += iq.size
        if self.blockierend:
            while not self._stopp.is_set():
                try:
                    self.q.put((start, iq), timeout=0.1)
                    return
                except queue.Full:
                    continue
        else:
            try:
                self.q.put_nowait((start, iq))
            except queue.Full:
                self.verworfen += iq.size

    def hole(self, max_bloecke: int = 1) -> list:
        out = []
        while len(out) < max_bloecke:
            try:
                out.append(self.q.get_nowait())
            except queue.Empty:
                break
        return out

    def stopp(self) -> None:
        self._stopp.set()

    def warte(self, timeout: float = 5.0) -> None:
        if self._thread is not None:
            self._thread.join(timeout)

    @property
    def beendet(self) -> bool:
        return self._fertig.is_set() and self.q.empty()

    @property
    def rueckstand(self) -> int:
        return self.q.qsize() * self.block


class DateiQuelle(Quelle):
    """Gibt eine Aufnahme wieder: tempo=1 in Echtzeit, tempo=0 so schnell wie möglich."""
    name = "Dateiwiedergabe"

    def __init__(self, pfad: str, fs: float, fmt: str = "int8", tempo: float = 1.0,
                 dauer: Optional[float] = None, referenzzeit: Optional[float] = None, **kw):
        super().__init__(fs, fmt, blockierend=tempo <= 0, **kw)
        self.pfad, self.tempo, self.dauer = pfad, tempo, dauer
        name_zeit = wa.zeit_aus_dateiname(pfad)
        self.referenzzeit = referenzzeit or name_zeit or nv.referenz_aus_datei(pfad)
        # Zeitvergleich des Wächters nur mit bekannter Startzeit (Angabe oder Dateiname)
        self.zeit_verlaesslich = (referenzzeit or name_zeit) is not None

    def _lauf(self) -> None:
        roh = np.memmap(self.pfad, dtype=self.fmt.dtype, mode="r")
        total = roh.size // 2
        if self.dauer is not None:
            total = min(total, int(self.dauer * self.fs))
        t0 = time.time()
        pos = 0
        while pos < total and not self._stopp.is_set():
            n = min(self.block, total - pos)
            iq = roh_zu_iq(np.asarray(roh[2 * pos:2 * (pos + n)]), self.fmt)
            if self.tempo > 0:
                warte = t0 + pos / self.fs / self.tempo - time.time()
                if warte > 0:
                    time.sleep(warte)
            self._liefere(iq)
            pos += n


class HackRFQuelle(Quelle):
    """Live-Daten von hackrf_transfer über die Standardausgabe – nur Empfang."""
    name = "HackRF"

    def __init__(self, par: hackrf.AufnahmeParameter, mitschnitt: Optional[str] = None,
                 programm: Optional[str] = None, **kw):
        super().__init__(par.fs, "int8", **kw)
        prog = programm or hackrf.finde_programm()
        if prog is None:
            raise FileNotFoundError(hackrf.INSTALLATIONSHINWEIS)
        par = hackrf.AufnahmeParameter(**{**par.__dict__, "dauer": None})
        self.befehl = hackrf.befehl("-", par, prog)       # prüft: nur Empfang
        self.mitschnitt = mitschnitt
        self.meldungen: deque = deque(maxlen=20)
        self.proc: Optional[subprocess.Popen] = None

    def _stderr(self) -> None:
        for roh in self.proc.stderr:
            zeile = roh.decode(errors="replace").strip()
            if zeile:
                self.meldungen.append(zeile)
                self.info.update(hackrf.werte_aus_zeile(zeile))

    def _lauf(self) -> None:
        hackrf.pruefe_nur_empfang(self.befehl)
        self.proc = subprocess.Popen(self.befehl, stdout=subprocess.PIPE, stderr=subprocess.PIPE,
                                     stdin=subprocess.DEVNULL)
        threading.Thread(target=self._stderr, daemon=True).start()
        datei = open(self.mitschnitt, "wb") if self.mitschnitt else None
        try:
            n_bytes = 2 * self.block
            while not self._stopp.is_set():
                roh = self.proc.stdout.read(n_bytes)
                if not roh:
                    break
                if not self.zeit_verlaesslich:
                    # Rechneruhr zum ersten Sample (für den Zeitvergleich des Wächters)
                    self.referenzzeit = time.time() - len(roh) / 2 / self.fs
                    self.zeit_verlaesslich = True
                if datei:
                    datei.write(roh)
                roh = roh[:len(roh) // 2 * 2]
                self._liefere(roh_zu_iq(np.frombuffer(roh, dtype=np.int8), self.fmt))
        finally:
            if datei:
                datei.close()
            if self.proc.poll() is None:
                self.proc.terminate()
                try:
                    self.proc.wait(3)
                except subprocess.TimeoutExpired:
                    self.proc.kill()
            code = self.proc.wait()
            if code not in (0, None) and not self._stopp.is_set():
                letzte = " | ".join(list(self.meldungen)[-3:])
                self.fehler = f"hackrf_transfer beendet (Code {code}): {letzte}"


# ---------------------------------------------------------------------------
# Ephemeriden-Zwischenspeicher
# ---------------------------------------------------------------------------
def standard_speicherpfad() -> str:
    if sys.platform == "darwin":
        basis = os.path.expanduser("~/Library/Caches/GPS-Lab")
    elif sys.platform.startswith("win"):
        basis = os.path.join(os.environ.get("LOCALAPPDATA", os.path.expanduser("~")), "GPS-Lab")
    else:
        basis = os.path.join(os.environ.get("XDG_CACHE_HOME", os.path.expanduser("~/.cache")),
                             "gpslab")
    return os.path.join(basis, "ephemeriden.json")


def gps_sekunden(unixzeit: float) -> float:
    """Ungefähre GPS-Zeit in Sekunden seit der GPS-Epoche (Schaltsekunden Standard)."""
    return unixzeit - nv.GPS_EPOCHE.timestamp() + po.SCHALTSEKUNDEN_STANDARD


class Ephemeridenspeicher:
    """Speichert empfangene Ephemeriden und Ionosphärenparameter als JSON."""

    def __init__(self, pfad: Optional[str]):
        self.pfad = pfad
        self.ephemeriden: Dict[int, dict] = {}
        self.iono_utc: Optional[dict] = None
        if pfad and os.path.exists(pfad):
            try:
                with open(pfad, encoding="utf-8") as fh:
                    d = json.load(fh)
                self.ephemeriden = {int(p): e for p, e in d.get("ephemeriden", {}).items()}
                self.iono_utc = d.get("iono_utc")
            except (OSError, ValueError):
                pass

    def gueltige(self, gps_s: float) -> Dict[int, dict]:
        """Ephemeriden, deren t_oe höchstens 2 h von gps_s entfernt ist."""
        out = {}
        for p, e in self.ephemeriden.items():
            if e.get("woche") is None:
                continue
            if abs(e["woche"] * nv.WOCHE_S + e["toe"] - gps_s) <= EPH_GUELTIG_S:
                out[p] = e
        return out

    def merke(self, prn: int, eph: dict) -> None:
        if eph.get("woche") is None:
            return
        self.ephemeriden[prn] = eph
        self._schreibe()

    def merke_iono(self, iono: dict) -> None:
        if iono != self.iono_utc:
            self.iono_utc = iono
            self._schreibe()

    def _schreibe(self) -> None:
        if not self.pfad:
            return
        try:
            os.makedirs(os.path.dirname(self.pfad) or ".", exist_ok=True)
            tmp = self.pfad + ".tmp"
            with open(tmp, "w", encoding="utf-8") as fh:
                json.dump({"ephemeriden": {str(p): e for p, e in self.ephemeriden.items()},
                           "iono_utc": self.iono_utc}, fh, indent=1, default=float)
            os.replace(tmp, self.pfad)
        except OSError:
            pass


# ---------------------------------------------------------------------------
# Satellitensuche im Hintergrund
# ---------------------------------------------------------------------------
def suchauftrag(iq: np.ndarray, start: int, fs: float, prns: Sequence[int],
                stufen: Sequence[int], min_sats: int) -> dict:
    """Sucht in iq (läuft in einem eigenen Prozess). Stufen: Integrationszeiten [ms].

    Die nächste Stufe läuft nur, wenn weniger als min_sats gefunden wurden.
    """
    from .acquisition import AcqParameter, acquire
    n = samples_pro_ms(fs)
    t0 = time.time()
    bestes = None
    for ms in stufen:
        if iq.size < ms * n:
            continue
        erg = acquire(iq, AcqParameter(fs=fs, ms=ms, prns=list(prns)), start_sample=start)
        funde = [{"prn": k.prn, "doppler": float(k.doppler),
                  "code_start": float(start + k.code_phase_samples),
                  "cn0": float(k.cn0_dbhz), "ms": ms} for k in erg.kanaele if k.ok]
        if bestes is None or len(funde) > len(bestes):
            bestes = funde
        if len(bestes) >= min_sats:
            break
    return {"funde": bestes or [], "rechenzeit": time.time() - t0,
            "stufen": list(stufen), "prns": len(prns)}


# ---------------------------------------------------------------------------
# Empfänger
# ---------------------------------------------------------------------------
@dataclass
class LiveParameter:
    fs: float = 4e6
    puffer_s: float = 3.0              # Ringpuffer
    fenster_s: float = 36.0            # gespeicherte Tracking-Daten je Kanal
    intervall: float = 1.0             # Position alle … s
    erste_suche_ms: Sequence[int] = (20, 200)
    nachsuche_ms: int = 200
    nachsuche_alle_s: float = 30.0
    min_sats: int = 4
    max_kanaele: int = 12
    nav_alle_s: float = 2.0
    maske_grad: float = 5.0
    ionosphaere: bool = True
    troposphaere: bool = True
    referenz: Optional[str] = po.REFERENZ_LOCATOR
    mittel_s: float = 30.0             # Zusammenfassung über die letzten … s
    speicher: Optional[str] = None     # Pfad des Ephemeriden-Zwischenspeichers (None = aus)
    warte_auf_suche: bool = False      # Wiedergabe: Signal anhalten, bis die Suche fertig ist
    prozess_fuer_suche: bool = True
    waechter: bool = True              # Störungs- und Spoofing-Wächter (Stufe 6A)
    waechter_par: wa.WaechterParameter = field(default_factory=wa.WaechterParameter)
    # Live: Kanal erst nach 4 s Schwäche aufgeben (kurze Abschattungen überbrücken)
    track: TrackParameter = field(default_factory=lambda: TrackParameter(verlust_dauer=4.0))


@dataclass
class LiveKanal:
    v: Kanalverfolger
    beginn: int                                    # Startsample
    subframes: Dict[int, nv.Subframe] = field(default_factory=dict)   # nach TOW-Zähler
    zeitmarke: Optional[tuple] = None              # (Codeperiode absolut, Sendezeit)
    eph: Optional[dict] = None
    eph_quelle: str = ""
    woche: Optional[int] = None
    naechste_nav: int = 0

    @property
    def prn(self) -> int:
        return self.v.prn


def _uhrzeit(sekunde_der_woche: float) -> str:
    t = sekunde_der_woche % 86400
    return f"{int(t // 3600):02d}:{int(t % 3600 // 60):02d}:{int(t % 60):02d}"


class LiveEmpfaenger:
    """Verarbeitet eine Quelle fortlaufend. Alle Methoden laufen in einem Thread."""

    def __init__(self, quelle: Quelle, par: Optional[LiveParameter] = None,
                 meldung: Optional[Callable[[str], None]] = None):
        self.quelle = quelle
        self.par = par or LiveParameter(fs=quelle.fs)
        self.par.track.fs = self.par.fs = quelle.fs
        self.fs = quelle.fs
        self.ring = Ringpuffer(self.fs, self.par.puffer_s)
        self.kanaele: Dict[int, LiveKanal] = {}
        self.verloren: Dict[int, str] = {}
        self.speicher = Ephemeridenspeicher(self.par.speicher)
        self.vorrat = self.speicher.gueltige(gps_sekunden(quelle.referenzzeit)) \
            if self.par.speicher else {}
        self.iono: Optional[dict] = self.speicher.iono_utc if self.par.speicher else None
        self.loesungen: deque = deque(maxlen=3600)
        self.pos_kanaele: List[po.Kanal] = []
        self.t0: Optional[float] = None
        self.naechste_pos = 0
        self.naechste_suche = int(0.1 * self.fs)
        self.suchen = 0
        self._suche = None
        self._ex = None
        self.erste_position_s: Optional[float] = None
        self.hinweis = "Warte auf Daten …"
        self.woche: Optional[int] = None
        self._iono_gesehen: set = set()
        self._iono_quelle = "Speicher" if self.iono is not None else ""
        self._spitzen = None
        self.naechster_blick = int(1.0 * self.fs)
        self.naechste_spitzen = int(15.0 * self.fs)
        self.waechter: Optional[wa.Waechter] = None
        if self.par.waechter:
            bezug = None
            if self.par.referenz:
                f = po.maidenhead_feld(self.par.referenz)
                bezug = po.lla_zu_ecef(f["lat"], f["lon"], 0.0)
            self.waechter = wa.Waechter(self.fs, self.par.waechter_par,
                                        quelle.fmt.vollaussteuerung, bezug,
                                        meldung=lambda t, text: self.melde(text))
        self._meldung = meldung
        self.meldungen: deque = deque(maxlen=200)
        self._neue: List[str] = []
        self.rechenzeit = 0.0
        self._last = deque(maxlen=50)       # (Signalzeit, Rechenzeit) für die Auslastung
        if self.vorrat:
            self.melde(f"Ephemeriden aus dem Zwischenspeicher: PRN "
                       f"{', '.join(map(str, sorted(self.vorrat)))}")

    # ---- Hilfen ------------------------------------------------------------
    def melde(self, text: str) -> None:
        zeile = f"{self.ring.ende / self.fs:7.1f} s  {text}"
        self.meldungen.append(zeile)
        self._neue.append(zeile)
        if self._meldung:
            self._meldung(zeile)

    def _executor(self):
        if self._ex is None:
            if self.par.prozess_fuer_suche:
                try:
                    import multiprocessing as mp
                    self._ex = ProcessPoolExecutor(1, mp_context=mp.get_context("spawn"))
                except (OSError, ValueError):
                    self._ex = None
            if self._ex is None:
                self._ex = ThreadPoolExecutor(1)
        return self._ex

    # ---- Hauptschritt ------------------------------------------------------
    def schritt(self, max_bloecke: int = 8) -> int:
        """Holt verfügbare Blöcke und verarbeitet sie. Rückgabe: Anzahl Blöcke."""
        if self.par.warte_auf_suche and self._suche is not None:
            self._suche_pruefen(warten=True)
        if self.par.warte_auf_suche and self._spitzen is not None:
            self._spitzen_pruefen(warten=True)
        bloecke = self.quelle.hole(max_bloecke)
        for start, iq in bloecke:
            t = time.time()
            self.ring.schreibe(start, iq)
            for lk in self.kanaele.values():
                lk.v.weiter(self.ring.ende)
            self._verluste()
            self._waechten()
            self._suche_pruefen()
            self._navigation()
            self._position()
            dt = time.time() - t
            self.rechenzeit += dt
            self._last.append((iq.size / self.fs, dt))
            if self.par.warte_auf_suche and self._suche is not None:
                self._suche_pruefen(warten=True)
            if self.par.warte_auf_suche and self._spitzen is not None:
                self._spitzen_pruefen(warten=True)
        return len(bloecke)

    def _verluste(self) -> None:
        for prn, lk in list(self.kanaele.items()):
            if lk.v.aktiv:
                continue
            del self.kanaele[prn]
            self.verloren[prn] = lk.v.status
            # Diagnose: C/N0 kurz vor dem Verlust und davor
            v = lk.v
            n = v.k - v.k0
            cn0 = v.daten["cn0"][:n]
            jetzt = cn0[-int(v.par.verlust_dauer * 1000):]
            davor = cn0[-12000:-int(v.par.verlust_dauer * 1000)]
            teile = []
            for name, x in (("zuletzt", jetzt), ("davor", davor)):
                x = x[np.isfinite(x)]
                if x.size:
                    teile.append(f"{name} {np.median(x):.0f}")
            pegel = self.quelle.info.get("dbfs")
            info = ("C/N0 " + ", ".join(teile) + " dB-Hz") if teile else ""
            if pegel is not None:
                info += f"; Pegel {pegel:.1f} dBFS"
            self.melde(f"PRN {prn}: {lk.v.status}" + (f" ({info})" if info else ""))
            if self.waechter:
                self.waechter.verlust(self.ring.ende / self.fs, prn)
            # verlorene Satelliten bald wieder suchen
            if self._suche is None:
                self.naechste_suche = min(self.naechste_suche, self.ring.ende + int(1.0 * self.fs))

    # ---- Wächter (Stufe 6A) -----------------------------------------------
    def _waechten(self) -> None:
        w = self.waechter
        if w is None:
            return
        self._spitzen_pruefen()
        if self.ring.ende < self.naechster_blick:
            return
        self.naechster_blick = self.ring.ende + int(1.0 * self.fs)
        t = self.ring.ende / self.fs
        iq, _ = self.ring.letzte(w.par.fft * w.par.bloecke)
        w.spektrum(t, iq)
        cn0 = {}
        for prn, lk in self.kanaele.items():
            v = lk.v
            n = v.k - v.k0
            if v.bitgrenze is None or n < 1:
                continue                                 # noch im Einschwingen
            c = v.daten["cn0"][max(0, n - 400):n]
            c = c[np.isfinite(c)]
            if c.size:
                cn0[prn] = float(c[-1])
        w.kanaele(t, cn0)
        # doppelte Spitzen: regelmäßig, wenn gerade keine Suche läuft
        if (self.ring.ende >= self.naechste_spitzen and self._suche is None
                and self._spitzen is None and cn0):
            ms = w.par.spitzen_ms
            iq, start = self.ring.letzte(ms * samples_pro_ms(self.fs))
            kan = []
            for prn in cn0:
                v = self.kanaele[prn].v
                n = v.k - v.k0
                kan.append((prn, float(v.daten["f_traeger"][n - 1]),
                            float(v.daten["sample"][n - 1])))
            self._spitzen = self._executor().submit(wa.spitzenauftrag, iq, start, self.fs,
                                                    kan, ms)
            self.naechste_spitzen = self.ring.ende + int(w.par.spitzen_alle_s * self.fs)

    def _spitzen_pruefen(self, warten: bool = False) -> None:
        if self._spitzen is None or not (warten or self._spitzen.done()):
            return
        try:
            erg = self._spitzen.result()
        except (BrokenProcessPool, OSError, RuntimeError):
            erg = None
        self._spitzen = None
        if erg and self.waechter:
            self.waechter.spitzen(self.ring.ende / self.fs, erg["ergebnis"])

    # ---- Satellitensuche ---------------------------------------------------
    def _suche_pruefen(self, warten: bool = False) -> None:
        if self._suche is not None:
            if not (warten or self._suche.done()):
                return
            try:
                erg = self._suche.result()
            except (BrokenProcessPool, OSError, RuntimeError) as e:
                self.melde(f"Suchprozess nicht verfügbar ({type(e).__name__}) – suche im Thread")
                self._ex = ThreadPoolExecutor(1)
                self.par.prozess_fuer_suche = False
                self._suche = None
                self.suchen -= 1
                self.naechste_suche = self.ring.ende
                return
            self._suche = None
            self._uebernimm(erg)
        if self.ring.ende < self.naechste_suche or self._spitzen is not None:
            return
        frei = [p for p in PRNS if p not in self.kanaele]
        if not frei or len(self.kanaele) >= self.par.max_kanaele:
            self.naechste_suche = self.ring.ende + int(self.par.nachsuche_alle_s * self.fs)
            return
        stufen = tuple(self.par.erste_suche_ms) if self.suchen == 0 else (self.par.nachsuche_ms,)
        n = max(stufen) * samples_pro_ms(self.fs)
        if self.ring.ende - int(0.1 * self.fs) < n:
            return                                    # noch nicht genug Signal
        iq, start = self.ring.letzte(n)
        self._suche = self._executor().submit(suchauftrag, iq, start, self.fs, frei, stufen,
                                              self.par.min_sats)
        self.suchen += 1
        self.melde(f"Satellitensuche ({'/'.join(map(str, stufen))} ms, {len(frei)} PRN) läuft …")
        abstand = self.par.nachsuche_alle_s if len(self.kanaele) >= self.par.min_sats else 5.0
        self.naechste_suche = self.ring.ende + int(abstand * self.fs)

    def _uebernimm(self, erg: dict) -> None:
        neu = []
        ziel = max(self.ring.anfang, self.ring.ende - int(0.2 * self.fs))
        for f in erg["funde"]:
            if f["prn"] in self.kanaele or len(self.kanaele) >= self.par.max_kanaele:
                continue
            # Startwert um ganze Codeperioden in die Gegenwart vorrechnen
            periode = self.fs / 1000.0 / (1 + f["doppler"] / F_L1)
            m = max(0, int(np.ceil((ziel - f["code_start"]) / periode)))
            start = KanalStart(f["prn"], f["doppler"], f["code_start"] + m * periode)
            v = Kanalverfolger(self.ring, start, self.par.track,
                               fenster_ms=int(self.par.fenster_s * 1000))
            v.weiter(self.ring.ende)
            lk = LiveKanal(v=v, beginn=int(start.code_start_sample),
                           naechste_nav=self.ring.ende + int(self.par.nav_alle_s * self.fs))
            self.kanaele[f["prn"]] = lk
            self.verloren.pop(f["prn"], None)
            neu.append(f"{f['prn']} ({f['cn0']:.0f} dB-Hz)")
        self.melde(f"Suche fertig ({erg['rechenzeit']:.1f} s): "
                   + (("neu " + ", ".join(neu)) if neu else "keine neuen Satelliten"))

    # ---- Navigationsdaten --------------------------------------------------
    def _navigation(self) -> None:
        for lk in self.kanaele.values():
            if self.ring.ende < lk.naechste_nav or lk.v.bitgrenze is None:
                continue
            lk.naechste_nav = self.ring.ende + int(self.par.nav_alle_s * self.fs)
            sp = lk.v.spur(kopie=False)
            nk = nv.dekodiere_kanal(sp, self.quelle.referenzzeit)
            for sf in nk.subframes:
                alt = lk.subframes.get(sf.tow_zaehler)
                if alt is None or (sf.ok and not alt.ok) or sum(sf.paritaet) > sum(alt.paritaet):
                    lk.subframes[sf.tow_zaehler] = sf
            for key in sorted(lk.subframes)[:-25]:
                del lk.subframes[key]
            mit_how = [sf for sf in nk.subframes if sf.paritaet[1]]
            if mit_how:
                sf = mit_how[-1]
                k_abs = int(nk.strom.periode[sf.bit]) + sp.k0
                if lk.zeitmarke is None:
                    self.melde(f"PRN {lk.prn}: Zeitmarke aus Subframe {sf.id} "
                               f"(TOW {sf.tow_s:.0f} s)")
                lk.zeitmarke = (k_abs, sf.tow_s)
            if nk.woche is not None:
                lk.woche = nk.woche
            sfs = [lk.subframes[k] for k in sorted(lk.subframes)]
            eph = nv.stelle_ephemeride_zusammen(sfs)
            if eph is not None:
                woche = lk.woche or self._woche()
                eph["woche"] = woche
                if lk.eph is None or lk.eph_quelle != "empfangen" or \
                        lk.eph.get("iode") != eph.get("iode"):
                    lk.eph, lk.eph_quelle = eph, "empfangen"
                    self.melde(f"PRN {lk.prn}: Ephemeride empfangen (IODE {eph.get('iode')})")
                    if self.waechter:
                        alt = self.vorrat.get(lk.prn)
                        if alt is not None and abs(nv._zeitdiff(eph["toe"], alt["toe"])) > \
                                EPH_GUELTIG_S:
                            alt = None
                        self.waechter.ephemeride(self.ring.ende / self.fs, lk.prn, eph, alt)
                    if self.par.speicher:
                        self.speicher.merke(lk.prn, eph)
            elif lk.eph is None and lk.prn in self.vorrat and lk.zeitmarke is not None:
                e = self.vorrat[lk.prn]
                if abs(nv._zeitdiff(lk.zeitmarke[1], e["toe"])) <= EPH_GUELTIG_S:
                    lk.eph, lk.eph_quelle = e, "Speicher"
                    self.melde(f"PRN {lk.prn}: Ephemeride aus dem Zwischenspeicher")
            for sf in sfs:
                schluessel = (lk.prn, sf.tow_zaehler)
                if not (sf.ok and sf.id == 4 and "dt_lsf" in sf.felder) \
                        or schluessel in self._iono_gesehen:
                    continue
                self._iono_gesehen.add(schluessel)     # jeden Subframe nur einmal auswerten
                iono = {k: v for k, v in sf.felder.items() if k in nv.FELDER_IONO_UTC}
                klob = [k for k in iono if k[:4] in ("alph", "beta")] + ["dt_ls"]
                neu = self.iono is None or self._iono_quelle != "empfangen"
                anders = self.iono is not None and any(
                    abs(iono[k] - self.iono.get(k, 0.0)) > 1e-12 * max(1.0, abs(iono[k]))
                    for k in klob)
                if neu or anders:
                    self.melde(f"Ionosphärenparameter {'aktualisiert' if not neu else 'empfangen'}"
                               f" (PRN {lk.prn}, GPS − UTC = {iono['dt_ls']:.0f} s)")
                    self.iono = iono
                    self._iono_quelle = "empfangen"
                    if self.par.speicher:
                        self.speicher.merke_iono(iono)

    def _woche(self) -> Optional[int]:
        """GPS-Woche: einmal bekannt, bleibt sie gemerkt (auch wenn alle Kanäle weg sind)."""
        for lk in self.kanaele.values():
            for w in (lk.woche, (lk.eph or {}).get("woche")):
                if w is not None:
                    self.woche = w
                    return w
        if self.woche is None and self.vorrat:
            self.woche = next(iter(self.vorrat.values())).get("woche")
        return self.woche

    # ---- Position ----------------------------------------------------------
    def _position(self) -> None:
        if self.ring.ende < self.naechste_pos:
            return
        self.naechste_pos = self.ring.ende + int(self.par.intervall * self.fs)
        kan = []
        ohne = []
        for lk in self.kanaele.values():
            if lk.eph is None or lk.zeitmarke is None:
                ohne.append(lk.prn)
                continue
            if lk.eph.get("gesundheit", 0) != 0:
                continue
            sp = lk.v.spur(kopie=False)
            d = sp.daten
            if len(d["sample"]) < 300:
                continue
            ok = (d["modus"] == MODUS_PLL) & np.isfinite(d["cn0"])
            kan.append(po.Kanal(lk.prn, lk.eph, d["sample"], ok, lk.zeitmarke[0] - sp.k0,
                                lk.zeitmarke[1], d["f_traeger"]))
        self.pos_kanaele = kan
        if len(kan) < 4:
            self.hinweis = (f"{len(kan)} von 4 Satelliten bereit"
                            + (f" – warte auf Navigationsdaten von PRN "
                               f"{', '.join(map(str, sorted(ohne)))}" if ohne else ""))
            return
        s = min(k.sample[-1] for k in kan) - 0.25 * self.fs
        mess = [(k.prn, t) for k in kan if (t := k.t_sv(s)) is not None]
        if len(mess) < 4:
            self.hinweis = f"nur {len(mess)} gültige Messungen zur Epoche"
            return
        if self.t0 is None:
            self.t0 = max(t for _, t in mess) + 0.070 - s / self.fs
        kor = po.Korrekturen(ionosphaere=self.par.ionosphaere,
                             troposphaere=self.par.troposphaere, iono_parameter=self.iono)
        lsg = po.loese(mess, {k.prn: k.eph for k in kan}, self.t0 + s / self.fs, kor,
                       self.par.maske_grad, sample=s)
        if lsg is None:
            self.hinweis = "keine Lösung (Geometrie oder Messfehler)"
            return
        self.loesungen.append(lsg)
        self.hinweis = ""
        if self.waechter:
            erwartet = None
            if self.quelle.zeit_verlaesslich:
                erwartet = (gps_sekunden(self.quelle.referenzzeit) + s / self.fs) % nv.WOCHE_S
            self.waechter.loesung(self.ring.ende / self.fs, lsg, kan, erwartet)
        if self.erste_position_s is None:
            self.erste_position_s = s / self.fs
            la, lo, h = lsg.lla
            self.melde(f"Erste Position nach {s / self.fs:.1f} s: {la:.5f}° {lo:.5f}° "
                       f"{po.maidenhead(la, lo, 8)} ({len(lsg.sats)} Satelliten)")

    # ---- Zustand für die Anzeige ------------------------------------------
    def _kanal_zustand(self, lk: LiveKanal, letzte: Optional[po.Loesung]) -> dict:
        v = lk.v
        n = v.k - v.k0
        d = v.daten
        cn0 = d["cn0"][:n]
        cn0 = cn0[np.isfinite(cn0)]
        lock = d["lock"][:n]
        lock = lock[np.isfinite(lock)]
        if v.bitgrenze is None:
            t = (self.ring.ende - lk.beginn) / self.fs
            zustand = "Einschwingen" if t < v.par.einschwingzeit else "Bitsuche"
        elif lk.eph is not None and lk.zeitmarke is not None:
            zustand = "bereit"
        elif lk.zeitmarke is not None:
            fehlt = sorted({1, 2, 3} - {sf.id for sf in lk.subframes.values() if sf.ok})
            zustand = "Ephemeride (fehlt SF " + ",".join(map(str, fehlt)) + ")" if fehlt \
                else "Ephemeride"
        else:
            zustand = "PLL, suche Präambel"
        az_el = letzte.az_el.get(lk.prn) if letzte else None
        if az_el is None and lk.eph is not None and letzte is not None:
            az_el = po.azimut_elevation(letzte.ecef, po.satellitenposition(lk.eph, letzte.t_gps))
        return {
            "prn": lk.prn, "zustand": zustand,
            "cn0": float(cn0[-1]) if cn0.size else None,
            "doppler": float(d["f_traeger"][n - 1]) if n else None,
            "lock": float(lock[-1]) if lock.size else None,
            "subframes": len(lk.subframes),
            "ephemeride": lk.eph_quelle if lk.eph is not None else "",
            "az": az_el[0] if az_el else None, "el": az_el[1] if az_el else None,
            "benutzt": bool(letzte and lk.prn in letzte.sats),
            "residuum": letzte.residuen.get(lk.prn) if letzte else None,
            "seit_s": (self.ring.ende - lk.beginn) / self.fs,
        }

    def auslastung(self) -> Optional[float]:
        sig = sum(a for a, _ in self._last)
        return sum(b for _, b in self._last) / sig if sig else None

    def zustand(self) -> dict:
        letzte = self.loesungen[-1] if self.loesungen else None
        z = {
            "laufzeit_s": self.ring.ende / self.fs,
            "quelle": self.quelle.name,
            "pegel_dbfs": self.quelle.info.get("dbfs"),
            "verworfen_s": self.quelle.verworfen / self.fs,
            "luecken_s": self.ring.luecken / self.fs,
            "rueckstand_s": self.quelle.rueckstand / self.fs,
            "auslastung": self.auslastung(),
            "suche_laeuft": self._suche is not None,
            "kanaele": [self._kanal_zustand(lk, letzte)
                        for _, lk in sorted(self.kanaele.items())],
            "verloren": dict(self.verloren),
            "erste_position_s": self.erste_position_s,
            "hinweis": self.hinweis,
            "meldungen": self._neue,
            "loesung": None, "zusammenfassung": None, "punkte": [],
            "iono_empfangen": self.iono is not None and self.iono != self.speicher.iono_utc
            if self.par.speicher else self.iono is not None,
            "fehler": self.quelle.fehler,
            "waechter": self.waechter.zustand() if self.waechter else None,
        }
        self._neue = []
        if letzte is not None:
            la, lo, h = letzte.lla
            woche = self._woche()
            z["loesung"] = {
                "breite": la, "laenge": lo, "hoehe": h, "locator": po.maidenhead(la, lo, 8),
                "satelliten": letzte.sats, "dop": letzte.dop, "rms": letzte.rms,
                "verworfen": letzte.verworfen,
                "gps_zeit": nv.gps_zeit_text(woche, letzte.t_gps),
                "utc": nv.gps_zeit_text(woche, letzte.t_gps - self._schaltsekunden())
                .replace(" GPS", " UTC"),
                "alter_s": (self.ring.ende - letzte.sample) / self.fs,
                "uhrzeit_utc": _uhrzeit(letzte.t_gps - self._schaltsekunden()),
                "az_el": {p: list(v) for p, v in letzte.az_el.items()},
            }
            grenze = letzte.sample - self.par.mittel_s * self.fs
            auswahl = [l for l in self.loesungen if l.sample >= grenze]
            z["zusammenfassung"] = po.zusammenfassung(
                auswahl, self.par.referenz, woche, self._schaltsekunden(),
                self.pos_kanaele or None)
            z["punkte"] = [[float(v) for v in l.ecef] + [l.sample / self.fs]
                           for l in list(self.loesungen)[-600:]]
        return z

    def _schaltsekunden(self) -> int:
        return int(self.iono["dt_ls"]) if self.iono else po.SCHALTSEKUNDEN_STANDARD

    # ---- Ablauf ------------------------------------------------------------
    def lauf(self, stopp: Optional[threading.Event] = None,
             rueckmeldung: Optional[Callable[[dict], None]] = None,
             takt: float = 1.0, dauer: Optional[float] = None) -> dict:
        """Läuft bis Stopp, Quellenende oder `dauer` Sekunden Signal. Rückgabe: letzter Zustand."""
        stopp = stopp or threading.Event()
        self.quelle.start()
        naechste = time.time() + takt
        try:
            while not stopp.is_set():
                n = self.schritt()
                if dauer is not None and self.ring.ende >= dauer * self.fs:
                    break
                if rueckmeldung and time.time() >= naechste:
                    rueckmeldung(self.zustand())
                    naechste = time.time() + takt
                if n == 0:
                    if self.quelle.beendet:
                        break
                    time.sleep(0.005)
        finally:
            self.quelle.stopp()
            self.quelle.warte(5.0)
            if self._ex is not None:
                self._ex.shutdown(wait=False, cancel_futures=True)
        z = self.zustand()
        z["beendet"] = True
        if rueckmeldung:
            rueckmeldung(z)
        return z
