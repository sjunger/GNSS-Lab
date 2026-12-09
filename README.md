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
| – | Aufnahme mit dem HackRF (nur Empfang) | fertig | `gpslab aufnahme` |
| – | Aufnahme prüfen (Pegel, Clipping, Spektrum) | fertig | `gpslab info` |
| – | Synthetischer Signalgenerator | fertig | `gpslab synth` |
| – | Oberfläche (Qt) für alle bisherigen Stufen | fertig | `gpslab-gui` / Desktop-Symbol |
| 1 | Acquisition (Satellitensuche) | fertig | `gpslab acq` → [Doku](docs/stufe1_acquisition.md) |
| 2 | Tracking (DLL, FLL/PLL, Bitsync) | fertig | `gpslab track` → [Doku](docs/stufe2_tracking.md) |
| 3 | Navigationsnachricht (Parität, TOW, Woche, Ephemeriden, Uhr) | fertig | `gpslab nav` → [Doku](docs/stufe3_navigation.md) |
| 4 | Positionsbestimmung (Pseudoentfernungen, Korrekturen, DOP, Locator, Plausibilität) | fertig | `gpslab pos` → [Doku](docs/stufe4_position.md) |
| 5 | Live-Betrieb (laufende Verarbeitung, Position jede Sekunde, Ephemeriden-Zwischenspeicher) | fertig | `gpslab live` → [Doku](docs/stufe5_live.md) |
| 6A | Wächter gegen Störung (Jamming) und Täuschung (Spoofing) | fertig | `gpslab waechter` → [Doku](docs/stufe6_waechter.md) |
| 6B… | weitere Erweiterungen (Genauigkeit, Galileo, EGNOS) | später | |

## Installation

Voraussetzung ist **Python 3.9 oder neuer**. Alles Weitere erledigt das
Installationsskript: Es legt eine virtuelle Umgebung `.venv` im Projektordner an,
installiert die Pakete (NumPy, SciPy, matplotlib, PySide6, pyqtgraph) und
erstellt ein Symbol **GPS-Lab** auf dem Schreibtisch.

| System | Python besorgen | Installieren | Starten |
|---|---|---|---|
| macOS | `brew install python` oder python.org | `./installieren.sh` | Symbol *GPS-Lab* (Schreibtisch, Programme) oder `./start.sh` |
| Linux | z. B. `sudo apt install python3 python3-venv` | `./installieren.sh` | Symbol *GPS-Lab* (Schreibtisch, Anwendungsmenü) oder `./start.sh` |
| Windows | python.org (Haken „Add python.exe to PATH“) | `installieren.bat` (Doppelklick) | Symbol *GPS-Lab* (Desktop, Startmenü) oder `start.bat` |

Optionen von `installieren.sh`: `--ohne-gui` (nur Kommandozeile, ohne Qt),
`--kein-desktop` (kein Symbol auf dem Schreibtisch). Symbole entfernen:
`.venv/bin/python -m gpslab.desktop --entfernen`.

Linux-Hinweis: Meldet Qt einen Fehler zum Plattform-Plugin „xcb“, fehlen
Systembibliotheken, unter Debian/Ubuntu z. B. `sudo apt install libxcb-cursor0
libxkbcommon-x11-0`.

Manuell (Entwicklung): `python3 -m venv .venv && .venv/bin/pip install -e ".[dev]"`.

## Oberfläche und Kommandozeile

Die **Oberfläche** führt in sechs Reitern durch die Stufen:

1. **Aufnahme:** mit dem HackRF aufnehmen (Start/Stopp, Live-Pegel), danach Pegel und Spektrum.
2. **Satellitensuche:** Balkendiagramm, Tabelle und Korrelationsfläche.
3. **Tracking:** Bits, C/N0, Doppler, Lock sowie eine Detailansicht je Kanal.
4. **Navigation:** Subframes, Parität, GPS-Zeit, Ephemeriden und Uhrkorrektur.
5. **Position:** Koordinaten, Locator, DOP, Himmelsansicht und Plausibilitätsprüfung.
6. **Live:** HackRF-Empfang (oder Wiedergabe) mit Kanalliste, Himmelsansicht und Position jede Sekunde,
   dazu die Wächter-Ampel und die Prüftabelle gegen Störung und Spoofing.

Über *Datei → Testsignal erzeugen* lässt sich ohne Hardware eine
synthetische Aufnahme erstellen. Einstellungen und die zuletzt geöffnete Datei
merkt sich das Programm.

Die **Kommandozeile** bietet dieselben Funktionen und eignet sich für Skripte:
`gpslab aufnahme | live | waechter | info | synth | acq | track | trackplot | nav | pos`
(jeweils mit `--help`).

## Aufnahme mit dem HackRF

In der Oberfläche: Reiter **1 · Aufnahme**, Dauer und Verstärkung wählen,
**Aufnahme starten**. Abtastrate und Mittenfrequenz kommen aus der Zeile oben.
Während der Aufnahme zeigt GPS-Lab Fortschritt und Pegel. Danach wird die
Datei übernommen und geprüft. Auf der Kommandozeile:

```bash
gpslab aufnahme gps_l1_60s.bin --dauer 60          # LNA 32 dB, VGA 30 dB, Antennenspeisung an
```

GPS-Lab ruft dafür `hackrf_transfer` auf (Paket `hackrf`, z. B. `brew install
hackrf`), und zwar **ausschließlich mit `-r` (Empfang)**. Befehle mit einer
Sendeoption (`-t`, `-c`, `-x`, `-R`) werden vor dem Start abgelehnt. Ein
PortaPack muss im HackRF-Modus sein. Die Antennenspeisung (Bias-Tee, 3,3 V)
versorgt eine aktive Antenne. Für Ephemeriden (Stufe 3/4) mindestens 40 s
aufnehmen, besser 60 s (480 MB bei 4 MS/s).

Entsprechender Befehl von Hand:

```bash
hackrf_transfer -r gps_l1.bin -f 1575420000 -s 4000000 -a 0 -l 32 -g 30 -p 1 -n 240000000
```

Antenne mit möglichst freier Sicht zum Himmel. Ein PortaPack-TCXO (±0,5…2 ppm)
hält den Frequenzversatz klein – daher ist der Standard-Doppler-Suchbereich
±10 kHz; ohne TCXO (±20 ppm) `--doppler 40000` verwenden.

## Schnellstart

```bash
gpslab info ~/gps_l1.bin --plot          # Pegel und Spektrum prüfen
gpslab acq  ~/gps_l1.bin --plot          # Satelliten suchen
gpslab acq  ~/gps_l1.bin --nachsuche 400 --json ergebnisse/acq.json
gpslab track ~/gps_l1.bin --acq ergebnisse/acq.json --plot   # Satelliten verfolgen
gpslab nav ~/gps_l1.bin --json ergebnisse/nav.json            # Navigationsnachricht
gpslab pos ~/gps_l1_60s.bin --plot                            # Position (≥ 40 s Aufnahme)
gpslab live                                                   # live mit dem HackRF
gpslab live --datei ~/gps_l1_60s.bin                          # Aufnahme in Echtzeit wiedergeben
gpslab waechter ~/gps_live_20261209_182533.bin --grafik w.png # auf Störung/Spoofing prüfen

# Ohne Hardware: synthetische Aufnahme erzeugen und auswerten
gpslab synth test.bin --dauer 1 --seed 1
gpslab acq test.bin                      # vergleicht automatisch mit test.bin.json

# Stör- und Spoofing-Szenarien – nur als Datei, niemals aussenden
gpslab synth stoer.bin --ort JO31jf --fs 2M --dauer 20 --stoerer cw:25:200k:12
gpslab synth spoof.bin --ort JO31jf --fs 2M --dauer 20 --spoofer JO31nr:0:48:60
gpslab waechter spoof.bin --fs 2M
```

## Projektstruktur

```
gpslab/
  konstanten.py    GPS-Konstanten (IS-GPS-200)
  cacode.py        C/A-Code-Generator PRN 1–32
  iq.py            IQ-Dateien lesen/schreiben (int8, uint8, int16, float32), Pegelstatistik
  signalgen.py     synthetischer Signalgenerator (Doppler, Code-Doppler, C/N0, ppm, Navigationsnachricht,
                   Störer und zeitlich begrenzte Signale – nur als Datei)
  acquisition.py   Stufe 1: PCPS-Acquisition, Versatzschätzung, Plausibilität
  tracking.py      Stufe 2: DLL, FLL/PLL, Bitsync, C/N0, Lock, Falsch-Lock-Detektor
  navigation.py    Stufe 3: Subframes, Parität, Ephemeriden, Uhrkorrektur, Kodierer
  position.py      Stufe 4: Bahnen, Pseudoentfernungen, Korrekturen, Ausgleich, DOP, Locator
  live.py          Stufe 5: Ringpuffer, Quellen, Hintergrundsuche, Zwischenspeicher, Live-Empfänger
  waechter.py      Stufe 6A: Prüfungen gegen Störung und Spoofing, Suche nach doppelten Spitzen
  plots.py         Grafiken für die Kommandozeile (matplotlib)
  hackrf.py        Aufnahme über hackrf_transfer (nur Empfang, Sendeoptionen gesperrt)
  cli.py           Kommandozeile `gpslab`
  gui.py           Oberfläche (PySide6 + pyqtgraph)
  desktop.py       Desktop-Symbole für macOS, Linux, Windows
  ressourcen/      App-Icon (PNG, ICO, ICNS)
installieren.sh / installieren.bat, start.sh / start.bat
werkzeuge/         Hilfsskripte (z. B. Icon erzeugen)
tests/             pytest-Tests (synthetische Daten)
docs/              Dokumentation je Stufe
referenz/          ursprüngliches Skript gps_acq.py (Ausgangspunkt)
```

## Tests

```bash
.venv/bin/pytest          # ca. 3 min, inkl. Oberflächen-Rauchtest (offscreen)
```

Geprüft werden u. a. die ersten 10 Chips aller 32 PRNs gegen IS-GPS-200, die
Auto-/Kreuzkorrelationseigenschaften der Gold-Codes, Pegel/C/N0/Navigationsbits
des Generators sowie Erkennung, Genauigkeit und Fehlalarmfreiheit der
Acquisition (mit und ohne TCXO, schwache Signale, Code-Doppler, andere
Abtastraten). Für das Tracking werden Code- und Trägerfehler, Bitgrenze,
fehlerfreie Navigationsbits und C/N0 gegen die Sollwerte des Generators
geprüft (45 bis 31 dB-Hz). Die Navigationsnachricht wird mit einem echten
Subframe als Prüfvektor, mit gestörten Bitströmen und Ende zu Ende geprüft,
einschließlich der Zeitmarke gegen den Generator. Für die Position erzeugt
der Generator bahnkonsistente Signale zu einem frei wählbaren Empfängerort;
die Lösung muss diesen Ort auf wenige Meter treffen.

## Lizenz

Copyright © Stefan Junger

GPS-Lab ist freie Software unter der GNU General Public License, Version 3
oder (nach Wahl) jeder späteren Version (GPL-3.0-or-later). Den vollständigen
Text enthält die Datei [LICENSE](LICENSE). Das Programm wird ohne jede
Gewährleistung bereitgestellt.
