"""Einlesen und Schreiben von IQ-Aufnahmen.

Unterstützte Formate (Samples jeweils I,Q,I,Q,… interleaved):

  int8     HackRF (hackrf_transfer -r), Vollaussteuerung ±128
  uint8    RTL-SDR (rtl_sdr), Offset 127,5
  int16    z. B. SoapySDR CS16, Vollaussteuerung ±32768
  float32  komplexe Gleitkommazahlen (cf32, GNU Radio), Vollaussteuerung ±1

Große Dateien werden per Memory-Mapping gelesen, d. h. es wird immer nur
der benötigte Ausschnitt in den Speicher geladen. Damit lassen sich auch
Aufnahmen von mehreren Minuten (mehrere GB) verarbeiten.
"""

from __future__ import annotations

import os
from dataclasses import dataclass
from typing import Iterator

import numpy as np


@dataclass(frozen=True)
class Format:
    name: str
    dtype: np.dtype
    offset: float        # wird vor der Skalierung abgezogen
    vollaussteuerung: float


FORMATE = {
    "int8": Format("int8", np.dtype(np.int8), 0.0, 128.0),
    "uint8": Format("uint8", np.dtype(np.uint8), 127.5, 128.0),
    "int16": Format("int16", np.dtype(np.int16), 0.0, 32768.0),
    "float32": Format("float32", np.dtype(np.float32), 0.0, 1.0),
}
# Gebräuchliche Alias-Namen
FORMATE["cs8"] = FORMATE["int8"]
FORMATE["cu8"] = FORMATE["uint8"]
FORMATE["cs16"] = FORMATE["int16"]
FORMATE["cf32"] = FORMATE["float32"]


def get_format(fmt: str) -> Format:
    try:
        return FORMATE[fmt.lower()]
    except KeyError:
        raise ValueError(f"Unbekanntes IQ-Format '{fmt}'. Erlaubt: {', '.join(sorted(FORMATE))}")


def anzahl_samples(path: str, fmt: str = "int8") -> int:
    """Anzahl komplexer Samples in der Datei."""
    f = get_format(fmt)
    return os.path.getsize(path) // (2 * f.dtype.itemsize)


def _rohdaten(path: str, f: Format) -> np.ndarray:
    return np.memmap(path, dtype=f.dtype, mode="r")


def read_iq(path: str, fmt: str = "int8", start: int = 0, count: int | None = None,
            remove_dc: bool = False) -> np.ndarray:
    """Liest `count` komplexe Samples ab Sample `start` als complex64.

    Die Werte bleiben in der Einheit des Formats (bei int8: LSB), damit
    Pegelangaben direkt vergleichbar sind.
    remove_dc: Mittelwert abziehen (entfernt den DC-Spike des HackRF).
    """
    f = get_format(fmt)
    raw = _rohdaten(path, f)
    total = raw.size // 2
    if count is None:
        count = total - start
    if start < 0 or start + count > total:
        raise ValueError(
            f"Datei zu kurz: {total} Samples vorhanden, benötigt {start + count} "
            f"(Start {start}, Anzahl {count})")
    seg = np.asarray(raw[2 * start: 2 * (start + count)], dtype=np.float32)
    if f.offset:
        seg = seg - f.offset
    iq = np.empty(count, dtype=np.complex64)
    iq.real = seg[0::2]
    iq.imag = seg[1::2]
    if remove_dc:
        iq -= iq.mean()
    return iq


def iter_blocks(path: str, fmt: str = "int8", block: int = 1 << 20, start: int = 0,
                count: int | None = None) -> Iterator[np.ndarray]:
    """Liefert die Datei blockweise (für speichersparende Verarbeitung langer Aufnahmen)."""
    total = anzahl_samples(path, fmt)
    end = total if count is None else min(total, start + count)
    pos = start
    while pos < end:
        n = min(block, end - pos)
        yield read_iq(path, fmt, pos, n)
        pos += n


def write_iq(path: str, iq: np.ndarray, fmt: str = "int8", append: bool = False) -> None:
    """Schreibt komplexe Samples im gewünschten Format (mit Rundung und Begrenzung)."""
    f = get_format(fmt)
    inter = np.empty(2 * iq.size, dtype=np.float64)
    inter[0::2] = iq.real
    inter[1::2] = iq.imag
    if f.dtype.kind in "iu":
        info = np.iinfo(f.dtype)
        inter = np.clip(np.round(inter + f.offset), info.min, info.max)
    with open(path, "ab" if append else "wb") as fh:
        inter.astype(f.dtype).tofile(fh)


@dataclass
class SignalStatistik:
    samples: int
    rms: float                 # Effektivwert in Format-Einheiten (LSB)
    dbfs: float                # Pegel relativ zur Vollaussteuerung
    dc: complex                # Gleichanteil
    clipping_anteil: float     # Anteil der Werte an der Aussteuerungsgrenze
    iq_amplitude_db: float     # Amplitudenungleichgewicht I/Q [dB]
    iq_phase_grad: float       # Phasenfehler I/Q [Grad] (aus Korrelation)


def statistik(iq_raw: np.ndarray, fmt: str = "int8") -> SignalStatistik:
    """Pegel und einfache Qualitätskennwerte eines Signalausschnitts."""
    f = get_format(fmt)
    dc = complex(iq_raw.mean())
    x = iq_raw - dc
    i, q = x.real.astype(np.float64), x.imag.astype(np.float64)
    p_i, p_q = np.mean(i * i), np.mean(q * q)
    rms = float(np.sqrt(p_i + p_q))
    grenze = f.vollaussteuerung - 1 if f.dtype.kind in "iu" else f.vollaussteuerung
    roh_i = iq_raw.real + 0.0
    roh_q = iq_raw.imag + 0.0
    clip = (np.count_nonzero(np.abs(roh_i) >= grenze) +
            np.count_nonzero(np.abs(roh_q) >= grenze)) / (2 * iq_raw.size)
    rho = np.mean(i * q) / np.sqrt(p_i * p_q) if p_i > 0 and p_q > 0 else 0.0
    return SignalStatistik(
        samples=int(iq_raw.size),
        rms=rms,
        dbfs=float(20 * np.log10(max(rms, 1e-12) / f.vollaussteuerung)),
        dc=dc,
        clipping_anteil=float(clip),
        iq_amplitude_db=float(10 * np.log10(p_i / p_q)) if p_q > 0 else 0.0,
        iq_phase_grad=float(np.degrees(np.arcsin(np.clip(rho, -1, 1)))),
    )


def spektrum(iq: np.ndarray, fs: float, nfft: int = 4096, max_bloecke: int = 500):
    """Gemitteltes Leistungsdichtespektrum (Welch, Hann-Fenster).

    Rückgabe: (Frequenzen [Hz], Leistung [dB, relativ])
    """
    n_bl = min(max_bloecke, iq.size // nfft)
    if n_bl < 1:
        raise ValueError("Zu wenige Samples für das Spektrum")
    win = np.hanning(nfft).astype(np.float32)
    bl = iq[: n_bl * nfft].reshape(n_bl, nfft) * win
    p = np.mean(np.abs(np.fft.fft(bl, axis=1)) ** 2, axis=0)
    p = np.fft.fftshift(p)
    freq = np.fft.fftshift(np.fft.fftfreq(nfft, 1 / fs))
    return freq, 10 * np.log10(p / p.max() + 1e-20)
