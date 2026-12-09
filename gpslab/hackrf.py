"""Aufnahme mit dem HackRF One über hackrf_transfer – ausschließlich Empfang.

GPS-Lab sendet niemals. Dieses Modul baut nur Befehle mit "-r" (Empfang in
eine Datei) und lehnt jeden Befehl ab, der eine Sendeoption enthält
(-t, -c, -x, -R). Die Prüfung läuft unmittelbar vor jedem Start.
"""

from __future__ import annotations

import os
import re
import shutil
import subprocess
from dataclasses import dataclass
from typing import List, Optional

from .konstanten import F_L1

PROGRAMM = "hackrf_transfer"

# Optionen von hackrf_transfer, die senden oder einen Sender ansteuern
SENDE_OPTIONEN = {"-t", "-c", "-x", "-R"}

LNA_STUFEN = tuple(range(0, 41, 8))          # 0 … 40 dB in 8-dB-Schritten
VGA_STUFEN = tuple(range(0, 63, 2))          # 0 … 62 dB in 2-dB-Schritten

INSTALLATIONSHINWEIS = (
    "hackrf_transfer nicht gefunden. Installation: macOS 'brew install hackrf', "
    "Debian/Ubuntu 'sudo apt install hackrf', Windows: PothosSDR oder hackrf-tools.")


@dataclass
class AufnahmeParameter:
    """Einstellungen einer Aufnahme (Standard wie die bisherigen Aufnahmen)."""
    dauer: Optional[float] = 60.0     # [s]; None = bis zum Abbruch (Live-Betrieb)
    fs: float = 4e6                   # Abtastrate [Hz]
    fc: float = F_L1                  # Mittenfrequenz [Hz]
    lna: int = 32                     # -l: LNA-Verstärkung (ZF) [dB]
    vga: int = 30                     # -g: VGA-Verstärkung (Basisband) [dB]
    verstaerker: bool = False         # -a: HF-Vorverstärker (+14 dB)
    antennenspeisung: bool = True     # -p: Bias-Tee 3,3 V für aktive Antenne

    @property
    def samples(self) -> int:
        return 0 if self.dauer is None else int(round(self.dauer * self.fs))

    @property
    def bytes(self) -> int:
        return 2 * self.samples          # int8 I + int8 Q


class SendeVerbot(ValueError):
    """Ein Befehl hätte den HackRF senden lassen."""


def pruefe_nur_empfang(befehl: List[str]) -> None:
    """Wirft SendeVerbot, wenn der Befehl nicht eindeutig ein Empfangsbefehl ist."""
    name = re.split(r"[\\/]", befehl[0])[-1].lower() if befehl else ""
    if name not in (PROGRAMM, PROGRAMM + ".exe"):
        raise SendeVerbot(f"Unerwartetes Programm: {befehl[:1]}")
    verboten = SENDE_OPTIONEN.intersection(befehl[1:])
    if verboten:
        raise SendeVerbot(f"Sendeoption(en) {', '.join(sorted(verboten))} sind in GPS-Lab verboten.")
    if befehl.count("-r") != 1:
        raise SendeVerbot("Der Befehl muss genau eine Empfangsoption -r enthalten.")


def befehl(pfad: str, par: AufnahmeParameter, programm: Optional[str] = None) -> List[str]:
    """Kommandozeile für hackrf_transfer (nur Empfang).

    pfad "-" schreibt die Samples auf die Standardausgabe (Live-Betrieb),
    par.dauer None nimmt ohne Längenbegrenzung auf.
    """
    if par.lna not in LNA_STUFEN:
        raise ValueError(f"LNA-Verstärkung {par.lna} dB ungültig (0–40 in 8-dB-Schritten)")
    if par.vga not in VGA_STUFEN:
        raise ValueError(f"VGA-Verstärkung {par.vga} dB ungültig (0–62 in 2-dB-Schritten)")
    if not 2e6 <= par.fs <= 20e6:
        raise ValueError("Abtastrate muss zwischen 2 und 20 MS/s liegen")
    if par.dauer is not None and par.dauer <= 0:
        raise ValueError("Dauer muss positiv sein")
    b = [programm or PROGRAMM, "-r", pfad,
         "-f", str(int(round(par.fc))), "-s", str(int(round(par.fs))),
         "-a", "1" if par.verstaerker else "0",
         "-l", str(par.lna), "-g", str(par.vga),
         "-p", "1" if par.antennenspeisung else "0"]
    if par.dauer is not None:
        b += ["-n", str(par.samples)]
    pruefe_nur_empfang(b)
    return b


# Übliche Installationsorte. Ein per Desktop-Symbol gestartetes Programm erbt
# unter macOS nur den Minimal-PATH (/usr/bin:/bin:…) ohne Homebrew.
SUCHORTE = [
    "/opt/homebrew/bin", "/usr/local/bin", "/opt/local/bin", "/usr/bin",
    os.path.expanduser("~/.local/bin"),
    r"C:\Program Files\PothosSDR\bin", r"C:\Program Files\HackRF\bin",
]


def finde_programm(zusatz_orte: Optional[List[str]] = None) -> Optional[str]:
    """Pfad zu hackrf_transfer: erst über PATH, dann an den üblichen Orten."""
    gefunden = shutil.which(PROGRAMM)
    if gefunden:
        return gefunden
    orte = list(zusatz_orte or []) + SUCHORTE
    return shutil.which(PROGRAMM, path=os.pathsep.join(o for o in orte if os.path.isdir(o)))


_LEISTUNG = re.compile(r"average power\s+(-?[\d.]+)\s*dBfs", re.IGNORECASE)
_RATE = re.compile(r"([\d.]+)\s*M(?:i)?B\s*/\s*[\d.]+\s*sec", re.IGNORECASE)
_UEBERLAUF = re.compile(r"(\d+)\s+overflows?", re.IGNORECASE)


def werte_aus_zeile(zeile: str) -> dict:
    """Liest Leistung [dBFS], Datenmenge der letzten Sekunde [MB] und Überläufe aus einer Statuszeile."""
    out = {}
    m = _LEISTUNG.search(zeile)
    if m:
        out["dbfs"] = float(m.group(1))
    m = _RATE.search(zeile)
    if m:
        out["mb"] = float(m.group(1))
    m = _UEBERLAUF.search(zeile)
    if m:
        out["ueberlaeufe"] = int(m.group(1))
    return out


def nimm_auf(pfad: str, par: AufnahmeParameter, ausgabe=print) -> int:
    """Startet hackrf_transfer (nur Empfang) und gibt seine Statuszeilen weiter.

    Rückgabe: Exit-Code von hackrf_transfer.
    """
    prog = finde_programm()
    if prog is None:
        raise FileNotFoundError(INSTALLATIONSHINWEIS)
    b = befehl(pfad, par, prog)
    ausgabe("Starte: " + " ".join(b))
    with subprocess.Popen(b, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True,
                          errors="replace") as proc:
        try:
            for zeile in proc.stdout:
                ausgabe(zeile.rstrip())
        except KeyboardInterrupt:
            proc.terminate()
            ausgabe("Aufnahme abgebrochen.")
        return proc.wait()
