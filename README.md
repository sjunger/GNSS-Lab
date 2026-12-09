# GPS-Lab

Ein schrittweise aufgebauter GPS-L1-C/A-Empfänger in Python, der IQ-Daten eines
**HackRF One** verarbeitet – von der Satellitensuche bis zur eigenen Position.
Lernprojekt: Jede Stufe ist einzeln nachvollziehbar, visualisierbar und mit
synthetischen Daten automatisch getestet (inspiriert vom 40C3-Vortrag
„Bare-metal GPS: Hello, satellite!“).

> **Nur Empfang.** Der synthetische Signalgenerator schreibt ausschließlich
> Dateien. Erzeugte GPS-Signale dürfen niemals ausgesendet werden.

## Stand

| Stufe | Inhalt | Status | Befehl |
|---|---|---|---|
| – | Aufnahme prüfen (Pegel, Clipping, Spektrum) | fertig | `gpslab info` |
| – | Synthetischer Signalgenerator | fertig | `gpslab synth` |
| 1 | Acquisition (Satellitensuche) | fertig | `gpslab acq` → [Doku](docs/stufe1_acquisition.md) |
| 2 | Tracking (DLL, FLL/PLL) | geplant | |
| 3 | Navigationsnachricht | geplant | |
| 4 | Positionsbestimmung | geplant | |
| 5 | Live-Betrieb und Oberfläche | geplant | |
| 6 | Erweiterungen (Jamming/Spoofing, Galileo, …) | später | |

## Installation (macOS)

```bash
cd GPS-Lab
python3 -m venv .venv
.venv/bin/pip install -e ".[dev]"     # numpy, matplotlib, scipy, pytest
```

Pflicht ist nur **NumPy**. matplotlib wird für Grafiken gebraucht, SciPy macht
die FFT mehrkernig (schneller, aber optional). Danach steht der Befehl
`gpslab` zur Verfügung (`.venv/bin/gpslab` bzw. nach `source .venv/bin/activate`
einfach `gpslab`). Alternativ: `python -m gpslab …`.

## Aufnahme mit dem HackRF

```bash
hackrf_transfer -r gps_l1.bin -f 1575420000 -s 4000000 -a 0 -l 32 -g 30 -p 1 -n 40000000
```

`-p 1` schaltet die Bias-Tee-Speisung (3,3 V) für die aktive Antenne ein;
`-n 40000000` entspricht 10 s bei 4 MS/s (80 MB). Antenne mit möglichst freier
Sicht zum Himmel. Ein PortaPack-TCXO (±0,5…2 ppm) hält den Frequenzversatz
klein – daher ist der Standard-Doppler-Suchbereich ±10 kHz; ohne TCXO
(±20 ppm) `--doppler 40000` verwenden.

## Schnellstart

```bash
gpslab info ~/gps_l1.bin --plot          # Pegel und Spektrum prüfen
gpslab acq  ~/gps_l1.bin --plot          # Satelliten suchen
gpslab acq  ~/gps_l1.bin --nachsuche 400 --json ergebnisse/acq.json

# Ohne Hardware: synthetische Aufnahme erzeugen und auswerten
gpslab synth test.bin --dauer 1 --seed 1
gpslab acq test.bin                      # vergleicht automatisch mit test.bin.json
```

## Projektstruktur

```
gpslab/
  konstanten.py    GPS-Konstanten (IS-GPS-200)
  cacode.py        C/A-Code-Generator PRN 1–32
  iq.py            IQ-Dateien lesen/schreiben (int8, uint8, int16, float32), Pegelstatistik
  signalgen.py     synthetischer Signalgenerator (Doppler, Code-Doppler, C/N0, ppm, Nav-Bits)
  acquisition.py   Stufe 1: PCPS-Acquisition, Versatzschätzung, Plausibilität
  plots.py         Grafiken (matplotlib, optional)
  cli.py           Kommandozeile `gpslab`
tests/             pytest-Tests (synthetische Daten)
docs/              Dokumentation je Stufe
referenz/          ursprüngliches Skript gps_acq.py (Ausgangspunkt)
```

## Tests

```bash
.venv/bin/pytest          # ca. 20 s
```

Geprüft werden u. a. die ersten 10 Chips aller 32 PRNs gegen IS-GPS-200, die
Auto-/Kreuzkorrelationseigenschaften der Gold-Codes, Pegel/C/N0/Navigationsbits
des Generators sowie Erkennung, Genauigkeit und Fehlalarmfreiheit der
Acquisition (mit und ohne TCXO, schwache Signale, Code-Doppler, andere
Abtastraten).
