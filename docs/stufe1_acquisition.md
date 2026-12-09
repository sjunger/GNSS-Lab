# Stufe 1 – Acquisition (Satellitensuche)

## Theorie in Kürze

Jeder GPS-Satellit sendet auf derselben Frequenz (1575,42 MHz) einen eigenen
**C/A-Code**: 1023 „Chips“ pro Millisekunde, ein Gold-Code aus zwei
Schieberegistern (G1, G2). Das Signal liegt am Boden etwa 20 dB *unter* dem
Rauschen – sichtbar wird es erst durch Korrelation mit dem passenden Code.

Unbekannt sind pro Satellit zwei Größen:

* **Codephase** – wo im 1-ms-Raster der Code beginnt (0…1023 Chips; ergibt
  später die Pseudoentfernung),
* **Doppler** – Frequenzverschiebung durch die Satellitenbewegung (±5 kHz)
  plus den gemeinsamen Versatz des Empfängeroszillators.

Die **Parallel Code Phase Search** mischt für jede Doppler-Hypothese einen
1-ms-Block auf 0 Hz und berechnet die Korrelation für alle Codephasen auf
einmal per FFT: `IFFT(FFT(Signal) · conj(FFT(Code)))`. Mehrere Millisekunden
werden **nichtkohärent** (Beträge) aufsummiert. Das ist unempfindlich gegen
die Bitwechsel der Navigationsdaten.

Weitere Details stehen im Kopf von [`gpslab/acquisition.py`](../gpslab/acquisition.py):
Bin-Verschiebung statt Neumischen, Code-Doppler-Korrektur.

### Erkennung

Ein Satellit gilt als gefunden, wenn **eines** der beiden Maße reicht:

| Maß | Bedeutung | Standard |
|---|---|---|
| Peak/Nebenpeak | anschaulich; nach oben begrenzt auf ≈ C/N0·1 ms + 1 | ≥ 2 |
| Signifikanz | (Peak − Rauschmittel) / σ; wächst mit √(Integrationszeit) | ≥ 10 σ |

Schwache Satelliten (unter ca. 33 dB-Hz) erreichen das Peak/Nebenpeak-Kriterium
nie, egal wie lange integriert wird. Über die Signifikanz werden sie mit langer
Integration (`--nachsuche 400`) trotzdem sicher gefunden. Reines Rauschen
erreicht im Test höchstens ca. 8 σ.

### Quarzversatz und Plausibilität

Alle Satelliten erscheinen um denselben Betrag verschoben (Oszillatorfehler
ε → −ε·f_L1). Der Versatz wird als Median der Funde geschätzt. Weil die
Satelliten-Doppler selbst über ±5 kHz streuen, ist die Schätzung nur auf etwa
±1–2 kHz genau; exakt wird sie erst mit der Positionslösung (Stufe 4).

Geprüft wird:

* Sat-Doppler innerhalb ±6 kHz,
* Versatz innerhalb ±5 ppm (TCXO),
* Verdacht auf Kreuzkorrelation (schwacher Fund im 1-kHz-Raster eines
  ≥ 20 dB stärkeren Satelliten).

Bei mindestens 3 Satelliten gilt der Versatz als sicher. Erst dann läuft die
**Nachsuche**: Die übrigen PRNs werden im schmalen Fenster um den Versatz mit
langer Integration durchsucht.

## Bedienung

```bash
gpslab acq DATEI [Optionen]
```

| Option | Standard | Bedeutung |
|---|---|---|
| `--fs` | 4e6 | Abtastrate |
| `--format` | int8 | int8 (HackRF), uint8, int16, float32 |
| `--fc` | 1575.42M | Mittenfrequenz der Aufnahme (Abweichung wird ausgeglichen) |
| `--skip` | 100 | Anfang überspringen [ms] |
| `--ms` | 20 | nichtkohärent summierte 1-ms-Blöcke |
| `--doppler` / `--step` | 10k / 250 | Suchbereich ± und Schrittweite [Hz] |
| `--schwelle` / `--signifikanz` | 2 / 10 | Erkennungsschwellen |
| `--nachsuche MS` | aus | zweiter Durchgang mit MS ms (z. B. 400) |
| `--prn` | 1-32 | Auswahl, z. B. `3,7,12` |
| `--json DATEI` | – | Ergebnis für das Tracking speichern |
| `--plot` / `--bild PNG` | – | Grafik anzeigen / speichern |
| `--flaeche PRN` | stärkster | PRN für die Korrelationsfläche |

Die Codephase in der JSON-Datei ist die **Verzögerung**: `code_start_sample_absolut`
ist das Sample in der Datei, an dem eine Codeperiode (Chip 0) beginnt. Genau
das braucht das Tracking.

Rechenzeit auf dem MacBook (M-Prozessor, mit SciPy): ca. 0,4 s für 32 PRNs
bei ±10 kHz und 20 ms; 1,5 s bei ±40 kHz.

## Beispiel: echte Aufnahme

Die Aufnahme `gps_l1.bin` (10 s, 4 MS/s, −33,8 dBFS, PortaPack-TCXO):

```
$ gpslab acq ~/gps_l1.bin --nachsuche 400
Suche PRN 1–32, Doppler +0 Hz ±10 kHz in 250-Hz-Schritten (81 Bins), 20 ms nichtkohärent …
  fertig in 0.4 s
Nachsuche: übrige PRNs im Fenster -2323 Hz ±6 kHz mit 400 ms …
  fertig in 4.4 s, neu gefunden: 13

 PRN  Peak/Neben  Signif.  SNR[dB]  C/N0*[dB-Hz]  Doppler gemessen  Sat-Doppler  Codephase[Chips]  Status
  23        4.51     38.8      9.7          39.2          -3726 Hz     -1403 Hz            664.08  GEFUNDEN
  13        1.72     20.3      3.2          30.3          +1051 Hz     +3374 Hz            949.20  GEFUNDEN (Nachsuche)
  10        2.54     18.6      7.0          36.1          -2323 Hz        +0 Hz             89.97  GEFUNDEN
  25        1.43     10.4      5.4          33.9          +2833 Hz     +5156 Hz            498.59  GEFUNDEN
  30        1.47      8.0      4.4             -          +5044 Hz            -            496.63
  …
Gefunden: 4 Satelliten: 10, 13, 23, 25
Gemeinsamer Frequenzversatz (Empfängeroszillator): -2323 Hz ≈ +1.47 ppm
```

**Gegenprobe:** Zwischen 2 s und 9 s der Aufnahme wandert die Codephase jedes
Fundes genau um den Betrag, den sein Doppler vorhersagt (Code-Doppler =
Doppler / 1540). Bei PRN 23 sind das +17,1 Chips, bei PRN 10 +10,5 Chips, bei
PRN 25 −12,6 Chips. Die Funde sind also echte Satelliten.

Die C/N0-Werte (30–39 dB-Hz) sind für freie Sicht niedrig; typisch wären
40–50 dB-Hz. Für bessere Aufnahmen hilft ein Antennenstandort mit freier Sicht
zum Himmel, eventuell auch etwas mehr Verstärkung (`-l 40`). Bei −34 dBFS
nutzt das Signal nur etwa ±3 LSB des 8-Bit-Wandlers.

## Synthetische Tests

```bash
gpslab synth test.bin --dauer 1 --seed 1 --ppm 1.5
gpslab acq test.bin
```

Liegt neben der Aufnahme eine `*.json` des Generators, vergleicht `acq` die
Ergebnisse automatisch mit den Sollwerten (ΔDoppler, ΔCodephase,
Fehlalarme). Typische Genauigkeit: Doppler ±50 Hz, Codephase ±0,05 Chips.
