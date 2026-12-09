"""Stufe 1 – Acquisition: Suche nach GPS-Satelliten in einer IQ-Aufnahme.

Verfahren: Parallel Code Phase Search (PCPS)
-------------------------------------------
Für jede Doppler-Hypothese f_d wird ein 1-ms-Block der Aufnahme mit
exp(−j2π·f_d·t) heruntergemischt und per FFT mit dem C/A-Code korreliert:

    r[k] = IFFT( FFT(x·e^{−j2πf_d t}) · conj(FFT(code)) )[k]

Damit erhält man die Korrelation für alle Codephasen k auf einmal. Die
Beträge |r|² mehrerer 1-ms-Blöcke werden aufaddiert (nichtkohärente
Summation) – das erhöht die Empfindlichkeit und ist unempfindlich gegen
Bitwechsel der Navigationsdaten.

Beschleunigungen
----------------
* Ein Frequenzversatz um ganze FFT-Bins (bei 1-ms-Blöcken: Vielfache von
  1 kHz) entspricht einer zyklischen Verschiebung des Spektrums. Gemischt
  und transformiert wird daher nur für die wenigen Nachkommaanteile
  (bei 250-Hz-Schritten: 4 Stück), der Rest ist ein np.roll.
* Alle PRNs werden gemeinsam (vektorisiert) korreliert.
* Ist SciPy installiert, rechnet die FFT auf allen CPU-Kernen.

Code-Doppler
------------
Der Code wird mit demselben relativen Faktor gestaucht wie der Träger
(f_d / f_L1, inkl. Quarzversatz). Bei ±40 kHz wandert die Codephase um
ca. 0,026 Chips pro ms; über viele Millisekunden verschmiert das den Peak.
Jeder Block wird daher im Frequenzbereich um den passenden Bruchteil eines
Samples zurückgeschoben (Phasenrampe).

Quarzversatz
------------
Ohne TCXO hat der HackRF ±20 ppm (bis ±30 kHz bei L1, Suchbereich ±40 kHz
nötig); mit dem TCXO des PortaPack sind es ±0,5…2 ppm (≤ ±3 kHz), daher
der Standard-Suchbereich ±10 kHz. Alle Satelliten erscheinen um denselben Betrag −ε·f_L1 verschoben (ε =
Quarzfehler des HackRF). Dieser gemeinsame Versatz wird als Median der
gefundenen Doppler geschätzt und abgezogen; übrig bleibt der eigentliche
Satelliten-Doppler (realistisch etwa ±5 kHz).
"""

from __future__ import annotations

import time
from dataclasses import dataclass, field
from typing import Dict, List, Optional, Sequence

import numpy as np

from .cacode import sampled_code
from .konstanten import CODE_LEN, F_CHIP, F_L1, PRNS

try:  # SciPy ist optional: mehrkernige FFT
    import scipy.fft as _sfft

    def _fft(a, axis=-1):
        return _sfft.fft(a, axis=axis, workers=-1)

    def _ifft(a, axis=-1):
        return _sfft.ifft(a, axis=axis, workers=-1)
except ImportError:  # pragma: no cover
    def _fft(a, axis=-1):
        return np.fft.fft(a, axis=axis)

    def _ifft(a, axis=-1):
        return np.fft.ifft(a, axis=axis)


@dataclass
class AcqParameter:
    """Einstellungen der Acquisition (Standardwerte für HackRF bei 4 MS/s)."""
    fs: float = 4e6                 # Abtastrate [Hz]
    ms: int = 20                    # Anzahl nichtkohärent summierter 1-ms-Blöcke
    doppler_max: float = 10000.0    # Suchbereich ± [Hz] um doppler_mitte (TCXO: ±10 kHz genügt)
    doppler_step: float = 250.0     # Schrittweite [Hz]
    doppler_mitte: float = 0.0      # Mitte des Suchbereichs [Hz]
    schwelle: float = 2.0           # Mindestverhältnis Peak/Nebenpeak
    z_schwelle: float = 10.0        # Mindest-Signifikanz (Peak über Rauschen in σ)
    max_sat_doppler: float = 6000.0  # Plausibilitätsgrenze |Sat-Doppler| [Hz]
    max_ppm: float = 5.0            # Plausibilitätsgrenze Quarzversatz [ppm] (TCXO ±0,5…2 ppm)
    code_doppler: bool = True       # Code-Doppler-Korrektur über die Blöcke
    prns: Sequence[int] = PRNS

    def dopplers(self) -> np.ndarray:
        d = np.arange(-self.doppler_max, self.doppler_max + self.doppler_step / 2,
                      self.doppler_step)
        return self.doppler_mitte + d


@dataclass
class AcqKanal:
    """Ergebnis der Suche für einen Satelliten (PRN)."""
    prn: int
    doppler: float                  # gemessener Doppler (inkl. Quarzversatz) [Hz]
    code_phase_samples: float       # Codebeginn im Suchfenster [Samples, interpoliert]
    code_phase_chips: float         # Code-Verzögerung [Chips]
    ratio: float                    # Peak / Nebenpeak
    snr_db: float                   # Peak / mittlerer Rauschboden [dB]
    signifikanz: float              # (Peak − Mittel) / Standardabweichung des Rauschens
    cn0_dbhz: float                 # geschätztes C/N0 [dB-Hz]
    peak: float                     # Korrelationsleistung (absolut)
    gefunden: bool = False          # Schwelle überschritten
    plausibel: bool = True          # Plausibilitätsprüfung bestanden
    sat_doppler: Optional[float] = None  # Doppler minus Quarzversatz [Hz]
    hinweis: str = ""
    nachsuche: bool = False         # erst in der Nachsuche gefunden

    @property
    def ok(self) -> bool:
        return self.gefunden and self.plausibel

    @property
    def status(self) -> str:
        if not self.gefunden:
            return ""
        return "GEFUNDEN" if self.plausibel else "UNPLAUSIBEL"


@dataclass
class AcqErgebnis:
    parameter: AcqParameter
    kanaele: List[AcqKanal]
    dopplers: np.ndarray
    doppler_profil: Dict[int, np.ndarray]     # je PRN: Maximum über Codephase je Doppler
    start_sample: int = 0
    rechenzeit: float = 0.0
    versatz_hz: Optional[float] = None
    versatz_ppm: Optional[float] = None
    versatz_sicher: bool = False              # mind. 3 Satelliten -> Schätzung belastbar
    hinweise: List[str] = field(default_factory=list)
    flaechen: Dict[int, np.ndarray] = field(default_factory=dict)  # [doppler, codephase]

    def kanal(self, prn: int) -> AcqKanal:
        return next(k for k in self.kanaele if k.prn == prn)

    def gefunden(self) -> List[AcqKanal]:
        return sorted([k for k in self.kanaele if k.ok], key=lambda k: k.prn)

    def als_dict(self) -> dict:
        """JSON-taugliche Darstellung (z. B. als Übergabe an das Tracking)."""
        p = self.parameter
        return {
            "stufe": "acquisition",
            "parameter": {
                "fs": p.fs, "ms": p.ms, "doppler_max": p.doppler_max,
                "doppler_step": p.doppler_step, "doppler_mitte": p.doppler_mitte,
                "schwelle": p.schwelle, "z_schwelle": p.z_schwelle, "max_sat_doppler": p.max_sat_doppler,
                "max_ppm": p.max_ppm,
                "code_doppler": p.code_doppler,
            },
            "start_sample": self.start_sample,
            "rechenzeit_s": round(self.rechenzeit, 3),
            "versatz_hz": self.versatz_hz,
            "versatz_ppm": self.versatz_ppm,
            "versatz_sicher": self.versatz_sicher,
            "hinweise": self.hinweise,
            "gefunden": [k.prn for k in self.gefunden()],
            "kanaele": [{
                "prn": k.prn, "status": k.status, "doppler_hz": round(k.doppler, 1),
                "sat_doppler_hz": None if k.sat_doppler is None else round(k.sat_doppler, 1),
                "code_phase_chips": round(k.code_phase_chips, 3),
                "code_phase_samples": round(k.code_phase_samples, 3),
                "code_start_sample_absolut": round(self.start_sample + k.code_phase_samples, 3),
                "ratio": round(k.ratio, 3), "snr_db": round(k.snr_db, 2),
                "signifikanz": round(k.signifikanz, 2),
                "cn0_dbhz": round(k.cn0_dbhz, 1), "nachsuche": k.nachsuche,
                "hinweis": k.hinweis,
            } for k in sorted(self.kanaele, key=lambda k: k.prn)],
        }


def samples_pro_ms(fs: float) -> int:
    n = int(round(fs / 1000.0))
    if n < CODE_LEN:
        raise ValueError(f"Abtastrate {fs/1e6:.3f} MS/s zu niedrig (mind. 1,023 MS/s)")
    return n


def korrelation(iq: np.ndarray, fs: float, ms: int, dopplers: np.ndarray,
                prns: Sequence[int], code_doppler: bool = True,
                flaechen_prns: Sequence[int] = (), max_elemente: int = 1 << 22):
    """Kern der PCPS-Suche.

    iq: mindestens ms·n Samples (n = Samples pro ms), DC bereits entfernt.
    Rückgabe: dict mit je PRN den Kennwerten des besten Peaks sowie
    Doppler-Profil und (auf Wunsch) vollständiger Korrelationsfläche.
    """
    n = samples_pro_ms(fs)
    if iq.size < n * ms:
        raise ValueError(f"Zu wenige Samples: {iq.size} < {n * ms}")
    prns = list(prns)
    P, D = len(prns), len(dopplers)
    blocks = np.ascontiguousarray(iq[: n * ms].reshape(ms, n), dtype=np.complex64)

    codes_f = np.conj(_fft(np.stack([sampled_code(p, fs, n) for p in prns]), axis=1)
                      ).astype(np.complex64)                          # [P, n]

    bin_hz = fs / n                       # Frequenzauflösung eines 1-ms-Blocks
    t = np.arange(n) / fs
    kk = np.fft.fftfreq(n) * n            # vorzeichenbehaftete FFT-Indizes
    m_idx = np.arange(ms)

    # Ergebnis-Puffer
    profil = np.zeros((P, D), dtype=np.float32)
    best_val = np.full(P, -1.0)
    best_row = np.zeros((P, n), dtype=np.float32)
    best_di = np.zeros(P, dtype=np.int64)
    summe = np.zeros(P, dtype=np.float64)
    flaechen = {p: np.zeros((D, n), dtype=np.float32) for p in flaechen_prns}
    fl_idx = {i: p for i, p in enumerate(prns) if p in flaechen}

    # PRNs in Gruppen aufteilen, damit das Zwischenergebnis [Pc, ms, n] klein bleibt
    pc = max(1, min(P, max_elemente // (ms * n)))

    # Doppler nach Nachkommaanteil (bezogen auf bin_hz) gruppieren
    q_all = np.round(dopplers / bin_hz).astype(np.int64)
    r_all = np.round(dopplers - q_all * bin_hz, 6)
    for r in np.unique(r_all):
        mix = np.exp(-2j * np.pi * r * t).astype(np.complex64)
        X = _fft(blocks * mix, axis=1)                                # [ms, n]
        for di in np.nonzero(r_all == r)[0]:
            Xs = np.roll(X, -q_all[di], axis=1)                       # Verschiebung um q Bins
            if code_doppler:
                # Codebeginn wandert pro Block um n·f_d/f_L1 Samples nach vorn
                s = m_idx * n * dopplers[di] / F_L1                   # [ms] Samples
                Xs = Xs * np.exp(-2j * np.pi * np.outer(s, kk) / n).astype(np.complex64)
            for p0 in range(0, P, pc):
                p1 = min(P, p0 + pc)
                c = _ifft(Xs[None, :, :] * codes_f[p0:p1, None, :], axis=2)
                pw = (c.real ** 2 + c.imag ** 2).sum(axis=1)          # [Pc, n]
                mx = pw.max(axis=1)
                profil[p0:p1, di] = mx
                summe[p0:p1] += pw.sum(axis=1)
                besser = mx > best_val[p0:p1]
                for j in np.nonzero(besser)[0]:
                    best_val[p0 + j] = mx[j]
                    best_row[p0 + j] = pw[j]
                    best_di[p0 + j] = di
                for j in range(p0, p1):
                    if j in fl_idx:
                        flaechen[fl_idx[j]][di] = pw[j - p0]
    mittel = summe / (D * n)
    return {
        "n": n, "profil": profil, "best_row": best_row, "best_di": best_di,
        "best_val": best_val, "mittel": mittel, "flaechen": flaechen,
    }


def _parabel(ym, y0, yp) -> float:
    """Lage des Scheitels einer Parabel durch drei Punkte (−1, 0, +1)."""
    nenner = ym - 2 * y0 + yp
    if nenner >= 0:
        return 0.0
    return float(np.clip(0.5 * (ym - yp) / nenner, -0.5, 0.5))


def kennwerte(roh: dict, prns: Sequence[int], dopplers: np.ndarray, fs: float,
              ms: int, schwelle: float, z_schwelle: float) -> List[AcqKanal]:
    """Bewertet die Korrelationsergebnisse je PRN (Peak, Nebenpeak, SNR, C/N0).

    Zwei Erkennungsmaße, von denen eines reichen muss:
      * Peak/Nebenpeak ≥ schwelle – anschaulich, aber nach oben durch
        C/N0·1 ms + 1 begrenzt: schwache Signale erreichen es nie, egal wie
        lange integriert wird.
      * Signifikanz z = (Peak − Mittel)/σ der Dopplerzeile ≥ z_schwelle –
        wächst mit der Wurzel der Integrationszeit und findet daher bei
        langer Integration auch schwache Satelliten. Reines Rauschen erreicht
        (32 PRNs, ±10 kHz) bei 20 ms höchstens z ≈ 8, bei 100 ms ≈ 6,5.
    """
    n = roh["n"]
    chips_pro_sample = F_CHIP / fs
    excl = int(np.ceil(1.5 / chips_pro_sample))      # ±1,5 Chips um den Peak ausblenden
    t_koh = n / fs                                    # kohärente Integrationszeit (1 ms)
    step = dopplers[1] - dopplers[0] if len(dopplers) > 1 else 0.0
    out = []
    for i, prn in enumerate(prns):
        row = roh["best_row"][i]
        di = int(roh["best_di"][i])
        ci = int(np.argmax(row))
        peak = float(row[ci])
        # Nebenpeak: Maximum derselben Dopplerzeile außerhalb ±1,5 Chips
        r2 = row.copy()
        r2[np.arange(ci - excl, ci + excl + 1) % n] = 0
        second = float(r2.max())
        maske = np.ones(n, dtype=bool)
        maske[np.arange(ci - excl, ci + excl + 1) % n] = False
        rausch = row[maske].astype(np.float64)
        sigma = float(rausch.std())
        z = (peak - float(rausch.mean())) / sigma if sigma > 0 else 0.0
        mittel = float(roh["mittel"][i])
        # Feinschätzung von Codephase und Doppler durch Parabel-Interpolation
        dc = _parabel(row[(ci - 1) % n], row[ci], row[(ci + 1) % n])
        prof = roh["profil"][i]
        dd = 0.0
        if 0 < di < len(dopplers) - 1:
            dd = _parabel(prof[di - 1], prof[di], prof[di + 1])
        cp_samples = (ci + dc) % n
        verh = peak / mittel if mittel > 0 else 0.0
        out.append(AcqKanal(
            prn=prn,
            doppler=float(dopplers[di] + dd * step),
            code_phase_samples=float(cp_samples),
            code_phase_chips=float((cp_samples * chips_pro_sample) % CODE_LEN),
            ratio=peak / second if second > 0 else float("inf"),
            snr_db=float(10 * np.log10(max(verh, 1e-12))),
            signifikanz=float(z),
            cn0_dbhz=float(10 * np.log10(max(verh - 1.0, 1e-3) / t_koh)),
            peak=peak,
            gefunden=bool(peak / max(second, 1e-30) >= schwelle or z >= z_schwelle),
        ))
    return out


def schaetze_versatz(kanaele: List[AcqKanal], max_sat_doppler: float):
    """Robuste Schätzung des gemeinsamen Frequenzversatzes (Median, iterativ).

    Rückgabe: (versatz_hz oder None, Liste der zum Versatz passenden PRNs)
    """
    kand = [k for k in kanaele if k.gefunden]
    if not kand:
        return None, []
    # Stärkste Kandidaten zuerst: Startwert ist der Median aller Funde
    versatz = float(np.median([k.doppler for k in kand]))
    passend = kand
    for _ in range(10):
        passend = [k for k in kand if abs(k.doppler - versatz) <= max_sat_doppler]
        if not passend:
            # kein Satellit passt zum Median: stärksten Fund als Anker nehmen
            anker = max(kand, key=lambda k: k.ratio)
            versatz = anker.doppler
            continue
        neu = float(np.median([k.doppler for k in passend]))
        if abs(neu - versatz) < 1e-6:
            break
        versatz = neu
    return versatz, [k.prn for k in passend]


def plausibilitaet(erg: AcqErgebnis) -> None:
    """Versatz schätzen, Sat-Doppler berechnen und auffällige Funde markieren."""
    p = erg.parameter
    versatz, passend = schaetze_versatz(erg.kanaele, p.max_sat_doppler)
    erg.hinweise = []
    if versatz is None:
        erg.versatz_hz = erg.versatz_ppm = None
        erg.versatz_sicher = False
        return
    erg.versatz_hz = versatz
    # Basisbandversatz = −ε·f_L1  ->  ε = −versatz / f_L1
    erg.versatz_ppm = -versatz / F_L1 * 1e6
    erg.versatz_sicher = len(passend) >= 3
    if not erg.versatz_sicher:
        erg.hinweise.append(
            f"Nur {len(passend)} Satellit(en) für die Versatzschätzung – Wert unsicher.")
    if abs(erg.versatz_ppm) > p.max_ppm:
        erg.hinweise.append(
            f"Quarzversatz {erg.versatz_ppm:+.1f} ppm größer als erwartet (±{p.max_ppm:g} ppm) – "
            "TCXO aktiv? Sonst --max-ppm anpassen.")

    for k in erg.kanaele:
        k.sat_doppler = k.doppler - versatz if k.gefunden else None
        k.plausibel = True
        k.hinweis = ""
        if k.gefunden and abs(k.sat_doppler) > p.max_sat_doppler:
            k.plausibel = False
            k.hinweis = (f"Sat-Doppler {k.sat_doppler:+.0f} Hz außerhalb "
                         f"±{p.max_sat_doppler:.0f} Hz")

    # Kreuzkorrelation: schwacher Fund im Doppler-Raster (Vielfache von 1 kHz)
    # eines sehr starken Satelliten (≥ 20 dB stärker) ist verdächtig.
    gef = [k for k in erg.kanaele if k.gefunden and k.plausibel]
    for schwach in gef:
        for stark in gef:
            if stark is schwach:
                continue
            delta = schwach.doppler - stark.doppler
            nahe = abs(delta - 1000 * round(delta / 1000)) <= p.doppler_step
            if nahe and stark.peak > 100 * schwach.peak:
                schwach.plausibel = False
                schwach.hinweis = f"mögliche Kreuzkorrelation mit PRN {stark.prn}"
                break


def lade_fenster(path: str, fmt: str, fs: float, ms: int, skip_ms: float) -> tuple:
    """Liest das Suchfenster aus der Datei (DC entfernt). Rückgabe (iq, start_sample)."""
    from .iq import read_iq
    n = samples_pro_ms(fs)
    start = int(round(skip_ms * fs / 1000.0))
    iq = read_iq(path, fmt, start, n * ms, remove_dc=True)
    return iq, start


def acquire(iq: np.ndarray, par: AcqParameter, start_sample: int = 0,
            flaechen_prns: Sequence[int] = ()) -> AcqErgebnis:
    """Komplette Acquisition auf einem Signalausschnitt (complex64, DC-frei)."""
    t0 = time.time()
    dopplers = par.dopplers()
    prns = list(par.prns)
    roh = korrelation(iq, par.fs, par.ms, dopplers, prns, par.code_doppler, flaechen_prns)
    kan = kennwerte(roh, prns, dopplers, par.fs, par.ms, par.schwelle, par.z_schwelle)
    erg = AcqErgebnis(
        parameter=par, kanaele=kan, dopplers=dopplers,
        doppler_profil={p: roh["profil"][i] for i, p in enumerate(prns)},
        start_sample=start_sample, flaechen=roh["flaechen"],
    )
    plausibilitaet(erg)
    erg.rechenzeit = time.time() - t0
    return erg


def nachsuche(erg: AcqErgebnis, iq: np.ndarray, ms: int) -> List[int]:
    """Zweiter, empfindlicherer Durchgang für bisher nicht gefundene PRNs.

    Nur sinnvoll, wenn der Quarzversatz sicher geschätzt ist: dann genügt ein
    schmales Doppler-Fenster (Versatz ± max_sat_doppler), was längere
    Integration (ms) bei gleicher Rechenzeit erlaubt.
    `iq` muss mindestens ms·n Samples ab demselben Startsample enthalten.
    Rückgabe: Liste der neu gefundenen PRNs.
    """
    if erg.versatz_hz is None or not erg.versatz_sicher:
        return []
    p = erg.parameter
    rest = [k.prn for k in erg.kanaele if not k.ok]
    if not rest:
        return []
    par2 = AcqParameter(fs=p.fs, ms=ms, doppler_max=p.max_sat_doppler,
                        doppler_step=p.doppler_step, doppler_mitte=erg.versatz_hz,
                        schwelle=p.schwelle, z_schwelle=p.z_schwelle,
                        max_sat_doppler=p.max_sat_doppler, max_ppm=p.max_ppm, code_doppler=p.code_doppler, prns=rest)
    t0 = time.time()
    dopplers = par2.dopplers()
    roh = korrelation(iq, p.fs, ms, dopplers, rest, p.code_doppler)
    neu_kan = kennwerte(roh, rest, dopplers, p.fs, ms, p.schwelle, p.z_schwelle)
    neu = []
    alt = {k.prn: i for i, k in enumerate(erg.kanaele)}
    for k in neu_kan:
        if k.gefunden:
            k.nachsuche = True
            erg.kanaele[alt[k.prn]] = k
            erg.doppler_profil[k.prn] = roh["profil"][rest.index(k.prn)]
            neu.append(k.prn)
    # Versatz nicht neu schätzen (bleibt aus dem ersten Durchgang), aber prüfen
    versatz = erg.versatz_hz
    for k in erg.kanaele:
        if k.prn in neu:
            k.sat_doppler = k.doppler - versatz
            if abs(k.sat_doppler) > p.max_sat_doppler:
                k.plausibel = False
                k.hinweis = "Sat-Doppler außerhalb des Bereichs"
    erg.rechenzeit += time.time() - t0
    return neu


def suche_gestuft(path: str, fmt: str, par: AcqParameter, skip_ms: float = 100,
                  nachsuche_ms: int = 400, lang_ms: int = 200, min_sats: int = 4,
                  meldung=print) -> tuple:
    """Satellitensuche, die bei wenigen Funden automatisch länger integriert.

    1. Schnelle Suche mit par.ms (Standard 20 ms) und – wenn der Quarzversatz
       sicher ist – Nachsuche mit nachsuche_ms im schmalen Fenster.
    2. Weniger als min_sats gefunden: erneute Suche mit lang_ms über den
       vollen Doppler-Bereich (≈10·log10(lang_ms/par.ms) dB empfindlicher),
       danach wieder Nachsuche.
    Rückgabe (AcqErgebnis, iq-Ausschnitt).
    """
    from dataclasses import replace
    from .iq import read_iq
    n = samples_pro_ms(par.fs)
    start = int(round(skip_ms * par.fs / 1000))
    ms_lesen = max(par.ms, nachsuche_ms or 0, lang_ms or 0)
    iq = read_iq(path, fmt, start, ms_lesen * n, remove_dc=True)
    if iq.size < par.ms * n:
        raise ValueError("Aufnahme zu kurz für die Satellitensuche")
    erg = acquire(iq, par, start_sample=start)
    if nachsuche_ms and iq.size >= nachsuche_ms * n:
        nachsuche(erg, iq, nachsuche_ms)
    if len(erg.gefunden()) < min_sats and lang_ms and lang_ms > par.ms and iq.size >= lang_ms * n:
        meldung(f"  nur {len(erg.gefunden())} Satellit(en) mit {par.ms} ms – suche mit "
                f"{lang_ms} ms Integration erneut …")
        erg2 = acquire(iq, replace(par, ms=lang_ms), start_sample=start)
        if nachsuche_ms and nachsuche_ms > lang_ms and iq.size >= nachsuche_ms * n:
            nachsuche(erg2, iq, nachsuche_ms)
        if len(erg2.gefunden()) > len(erg.gefunden()):
            erg = erg2
    return erg, iq
