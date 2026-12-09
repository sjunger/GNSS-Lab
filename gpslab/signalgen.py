"""Synthetischer GPS-L1-C/A-Signalgenerator (nur als Datei, wird nie ausgesendet).

Erzeugt komplexe Basisband-Samples, wie sie ein SDR nach dem Heruntermischen
auf 0 Hz liefern würde – inklusive der typischen Unzulänglichkeiten eines
HackRF One:

  * mehrere Satelliten mit eigenem Doppler, eigener Codephase und C/N0
  * Code-Doppler (Code wird mit dem Träger gestaucht/gestreckt, Faktor 1/1540)
  * 50-bit/s-Navigationsbits (synchron zu den Codeperioden) – zufällig oder
    als echte Navigationsnachricht mit Parität, TOW und Beispiel-Ephemeriden
  * Quarzversatz des Empfängers in ppm – wirkt auf Mischfrequenz UND Abtastrate
  * weißes Gaußsches Rauschen, Pegel in dBFS, int8-Quantisierung, DC-Offset
  * Störer (Dauerträger oder Rauschen, zeitlich begrenzt) und zeitlich
    begrenzte Satellitensignale – damit lassen sich Jamming- und
    Spoofing-Szenarien für den Wächter (Stufe 6) als Datei nachstellen

Modell des Quarzversatzes ε (= ppm·1e-6): Der Empfänger zählt Samples mit der
Rate fs·(1+ε) und mischt mit f_L1·(1+ε). Für Sample n gilt die wahre Zeit
τ = n / (fs·(1+ε)). Im Basisband erscheint damit jeder Satellit bei etwa
f_doppler − ε·f_L1; der gemeinsame Anteil −ε·f_L1 ist der "Quarzversatz",
den die Acquisition schätzt.

Konvention Codephase: `code_phase` [Chips] ist die Verzögerung des Codes –
der Codebeginn (Chip 0) liegt bei Sample code_phase·fs/f_chip. Genau diesen
Wert liefert die Acquisition als `code_phase_chips` zurück.

Die Sendung erzeugter Signale ist nicht vorgesehen und nicht erlaubt.
"""

from __future__ import annotations

import json
from dataclasses import asdict, dataclass, field
from typing import Optional, Sequence

import numpy as np

from .cacode import ca_code
from .iq import get_format, write_iq
from .konstanten import BITRATE, CODE_LEN, CODES_PRO_BIT, F_CHIP, F_L1


@dataclass
class SatSignal:
    """Parameter eines simulierten Satellitensignals."""
    prn: int
    doppler: float = 0.0           # Satelliten-Doppler [Hz] (ohne Quarzversatz)
    doppler_rate: float = 0.0      # Änderung des Dopplers [Hz/s] (real bis ca. ±1 Hz/s)
    code_phase: float = 0.0        # Code-Verzögerung beim ersten Sample [Chips]
    cn0: float = 45.0              # Träger-Rausch-Leistungsdichte [dB-Hz]
    carrier_phase: float = 0.0     # Anfangsphase des Trägers [rad]
    nav_bits: Optional[Sequence[int]] = None   # ±1-Folge; None = Nachricht oder zufällig
    nav_tow_s: Optional[float] = None          # Navigationsnachricht: Sendezeit (Sekunde der
                                               # GPS-Woche) am Beginn von Bit 0; None = Zufallsbits
    nav_woche: int = 2448                      # GPS-Woche der Navigationsnachricht
    bit_offset_ms: int = 0         # Wie viele ms das erste Bit schon läuft (0–19)
    seed: Optional[int] = None     # für zufällige Navigationsbits
    start_s: float = 0.0           # Signal erst ab dieser Zeit [s] (z. B. Spoofer)
    ende_s: Optional[float] = None # Signal nur bis zu dieser Zeit [s]


@dataclass
class Stoerer:
    """Störsignal (nur für synthetische Dateien).

    art "cw": unmodulierter Träger bei `frequenz` (Basisband) – schmale Linie
    art "rauschen": weißes Rauschen über das ganze Band – Pegel steigt
    js_db: Leistung relativ zur Rauschleistung des Empfängers [dB]
    """
    art: str = "cw"
    js_db: float = 20.0
    frequenz: float = 0.0
    start_s: float = 0.0
    ende_s: Optional[float] = None


@dataclass
class Szenario:
    """Vollständige Beschreibung einer synthetischen Aufnahme."""
    fs: float = 4e6
    ppm: float = 0.0               # Quarzversatz des Empfängers [ppm]
    pegel_dbfs: float = -31.5      # Gesamtpegel (Rauschen + Signale) [dBFS]
    dc: complex = 0j               # DC-Offset [LSB]
    seed: Optional[int] = None
    sats: list = field(default_factory=list)
    stoerer: list = field(default_factory=list)

    def gemessener_doppler(self, sat: SatSignal) -> float:
        """Frequenz, unter der der Satellit im Basisband erscheint [Hz]."""
        eps = self.ppm * 1e-6
        return (sat.doppler - eps * F_L1) / (1 + eps)

    def versatz_hz(self) -> float:
        """Gemeinsamer Frequenzversatz durch den Quarz [Hz]."""
        eps = self.ppm * 1e-6
        return -eps * F_L1 / (1 + eps)


class Generator:
    """Erzeugt die Samples eines Szenarios blockweise mit stetiger Phase."""

    def __init__(self, sz: Szenario, n_total: int):
        self.sz = sz
        self.rng = np.random.default_rng(sz.seed)
        eps = sz.ppm * 1e-6
        self.dt = 1.0 / (sz.fs * (1 + eps))         # wahre Zeit pro Sample
        # Rauschen mit Varianz 1 (komplex), Signalamplituden relativ dazu:
        # C/N0 = A² / N0 mit N0 = σ²/fs  ->  A = sqrt(10^(cn0/10) / fs)
        self.amp = [np.sqrt(10 ** (s.cn0 / 10) / sz.fs) for s in sz.sats]
        p_total = 1.0 + sum(a * a for a in self.amp)
        self.skala = 128.0 * 10 ** (sz.pegel_dbfs / 20) / np.sqrt(p_total)
        # Navigationsbits vorbereiten (zufällig, falls nicht vorgegeben)
        dauer = n_total * self.dt
        n_bits = int(np.ceil(dauer * BITRATE * 1.01)) + 3
        self.bits = []
        for s in sz.sats:
            if s.nav_bits is not None:
                b = np.asarray(s.nav_bits, dtype=np.float32)
            elif s.nav_tow_s is not None:
                from .navigation import kodiere_nachricht
                nb = kodiere_nachricht(s.prn, s.nav_tow_s, n_bits, s.nav_woche)
                b = (1.0 - 2.0 * nb).astype(np.float32)      # Bit 0 -> +1, Bit 1 -> −1
            else:
                r = np.random.default_rng(s.seed if s.seed is not None else
                                          (None if sz.seed is None else sz.seed * 100 + s.prn))
                b = r.choice(np.array([-1.0, 1.0], dtype=np.float32), n_bits)
            self.bits.append(b)
        self.codes = [ca_code(s.prn) for s in sz.sats]
        # Störer: eigener Zufallsgenerator, damit das Grundrauschen unverändert bleibt
        self.rng_stoer = np.random.default_rng(None if sz.seed is None else sz.seed + 7919)

    def _doppler_zyklen(self, i: int, tau):
        s = self.sz.sats[i]
        return s.doppler * tau + 0.5 * s.doppler_rate * tau * tau

    def _chips(self, i: int, tau):
        """Empfangene Codephase [Chips] zur wahren Zeit tau (Code wächst mit dem Doppler)."""
        s = self.sz.sats[i]
        return F_CHIP * (tau + self._doppler_zyklen(i, tau) / F_L1) - s.code_phase

    def _traeger_zyklen(self, i: int, tau):
        return self._doppler_zyklen(i, tau) - self.sz.ppm * 1e-6 * F_L1 * tau

    # --- Sollwerte für Tests (Index i = Position in sz.sats) ---
    def soll_chips(self, i: int, sample) -> np.ndarray:
        """Codephase [Chips, fortlaufend] an (gebrochenen) Sample-Positionen."""
        return self._chips(i, np.asarray(sample, dtype=np.float64) * self.dt)

    def soll_doppler(self, i: int, sample) -> np.ndarray:
        """Im Basisband gemessene Frequenz [Hz, pro Nominalsekunde] an Sample-Positionen."""
        s = self.sz.sats[i]
        tau = np.asarray(sample, dtype=np.float64) * self.dt
        eps = self.sz.ppm * 1e-6
        return (s.doppler + s.doppler_rate * tau - eps * F_L1) / (1 + eps)

    def soll_bit(self, i: int, sample) -> np.ndarray:
        """Navigationsbit (±1), das an den Sample-Positionen gesendet wird."""
        s = self.sz.sats[i]
        idx = np.floor(self.soll_chips(i, sample)).astype(np.int64)
        periode = np.floor_divide(idx, CODE_LEN) + s.bit_offset_ms
        b = self.bits[i]
        return b[np.floor_divide(periode, CODES_PRO_BIT) % len(b)]

    def block(self, start: int, n: int) -> np.ndarray:
        """Samples [start, start+n) als complex64 in LSB (noch nicht quantisiert)."""
        sz = self.sz
        tau = (start + np.arange(n, dtype=np.float64)) * self.dt
        sig = np.zeros(n, dtype=np.complex128)
        for i, (s, a, code, bits) in enumerate(zip(sz.sats, self.amp, self.codes, self.bits)):
            # Code: Chiprate inkl. Code-Doppler
            chips = self._chips(i, tau)
            code_idx = np.floor(chips).astype(np.int64)
            c = code[code_idx % CODE_LEN]
            # Navigationsbit: wechselt nur an Codeperioden-Grenzen
            periode = np.floor_divide(code_idx, CODE_LEN) + s.bit_offset_ms
            bit_idx = np.floor_divide(periode, CODES_PRO_BIT)
            d = bits[bit_idx % len(bits)]
            # Träger: Basisbandphase = Doppler-Phase − Quarzversatz (in Zyklen, Modulo 1)
            zyklen = np.mod(self._traeger_zyklen(i, tau), 1.0)
            beitrag = a * c * d * np.exp(1j * (2 * np.pi * zyklen + s.carrier_phase))
            sig += beitrag * _fenster(tau, s.start_s, s.ende_s)
        for st in sz.stoerer:
            an = _fenster(tau, st.start_s, st.ende_s)
            if not np.any(an):
                continue
            amp = 10 ** (st.js_db / 20)
            if st.art == "cw":
                sig += an * amp * np.exp(2j * np.pi * np.mod(st.frequenz * tau, 1.0))
            elif st.art == "rauschen":
                w = self.rng_stoer.standard_normal((n, 2))
                sig += an * amp * (w[:, 0] + 1j * w[:, 1]) / np.sqrt(2)
            else:
                raise ValueError(f"unbekannte Störerart {st.art!r} (cw oder rauschen)")
        # I und Q verschränkt ziehen: Ergebnis unabhängig von der Blockgröße
        w = self.rng.standard_normal((n, 2))
        noise = (w[:, 0] + 1j * w[:, 1]) / np.sqrt(2)
        out = (sig + noise) * self.skala + sz.dc
        return out.astype(np.complex64)


def _fenster(tau: np.ndarray, start: float, ende: Optional[float]):
    """1 innerhalb [start, ende), sonst 0 (als float-Array)."""
    an = tau >= start
    if ende is not None:
        an &= tau < ende
    return an.astype(np.float64)


def erzeuge(sz: Szenario, n: int, start: int = 0) -> np.ndarray:
    """Erzeugt n Samples (complex64, LSB-Skala, nicht quantisiert)."""
    return Generator(sz, start + n).block(start, n)


def quantisiere_int8(iq: np.ndarray) -> np.ndarray:
    """Rundet auf int8 wie der HackRF (Wertebereich −128 … 127), Rückgabe complex64."""
    i = np.clip(np.round(iq.real), -128, 127)
    q = np.clip(np.round(iq.imag), -128, 127)
    return (i + 1j * q).astype(np.complex64)


def erzeuge_datei(path: str, sz: Szenario, dauer: float, fmt: str = "int8",
                  block: int = 1 << 20, meta: bool = True) -> int:
    """Schreibt eine synthetische Aufnahme blockweise in eine Datei.

    Für Formate außer float32 wird der Pegel in LSB des Zielformats skaliert.
    Gibt die Anzahl geschriebener Samples zurück. Optional wird daneben eine
    JSON-Datei mit allen Szenario-Parametern abgelegt (Sollwerte für Tests).
    """
    f = get_format(fmt)
    n_total = int(round(dauer * sz.fs))
    gen = Generator(sz, n_total)
    faktor = f.vollaussteuerung / 128.0
    pos = 0
    while pos < n_total:
        n = min(block, n_total - pos)
        write_iq(path, gen.block(pos, n) * faktor, fmt, append=pos > 0)
        pos += n
    if meta:
        with open(path + ".json", "w", encoding="utf-8") as fh:
            json.dump(szenario_als_dict(sz, dauer, fmt), fh, indent=2, ensure_ascii=False)
    return n_total


def szenario_als_dict(sz: Szenario, dauer: float, fmt: str) -> dict:
    sats = []
    for s in sz.sats:
        d = asdict(s)
        d["nav_bits"] = None if s.nav_bits is None else [int(b) for b in s.nav_bits]
        d["gemessener_doppler"] = sz.gemessener_doppler(s)
        sats.append(d)
    return {
        "hinweis": "Synthetische GPS-Aufnahme von gpslab – nur zur Auswertung, niemals aussenden.",
        "fs": sz.fs, "dauer_s": dauer, "format": fmt, "ppm": sz.ppm,
        "versatz_hz": sz.versatz_hz(), "pegel_dbfs": sz.pegel_dbfs,
        "dc": [sz.dc.real, sz.dc.imag], "seed": sz.seed, "satelliten": sats,
        "stoerer": [asdict(st) for st in sz.stoerer],
    }


def zufalls_szenario(anzahl: int = 8, fs: float = 4e6, ppm: float = 0.0,
                     cn0_bereich=(38.0, 50.0), seed: Optional[int] = None,
                     pegel_dbfs: float = -31.5, nav_tow_s: Optional[float] = None,
                     nav_woche: int = 2448) -> Szenario:
    """Zufällige, realistische Satellitenkonstellation (Doppler ±4,5 kHz).

    nav_tow_s: Sendezeit für echte Navigationsnachrichten (alle Satelliten
    gemeinsam); None = Zufallsbits.
    """
    rng = np.random.default_rng(seed)
    prns = sorted(rng.choice(np.arange(1, 33), anzahl, replace=False).tolist())
    sats = [SatSignal(prn=int(p),
                      doppler=float(rng.uniform(-4500, 4500)),
                      code_phase=float(rng.uniform(0, CODE_LEN)),
                      cn0=float(rng.uniform(*cn0_bereich)),
                      carrier_phase=float(rng.uniform(0, 2 * np.pi)),
                      bit_offset_ms=int(rng.integers(0, CODES_PRO_BIT)),
                      nav_tow_s=nav_tow_s, nav_woche=nav_woche)
            for p in prns]
    return Szenario(fs=fs, ppm=ppm, pegel_dbfs=pegel_dbfs, seed=seed, sats=sats)
