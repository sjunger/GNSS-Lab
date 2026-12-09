# Stufe 2 – Tracking

## Theorie in Kürze

Die Acquisition liefert nur grobe Startwerte (Doppler ±50 Hz, Codephase
±0,05 Chips). Das Tracking hält für jeden Satelliten eine lokale Kopie von
Code und Träger synchron zum empfangenen Signal und misst dabei laufend
Codephase, Trägerfrequenz und -phase. Das ist die Grundlage für die
Navigationsbits (Stufe 3) und die Pseudoentfernungen (Stufe 4).

**Code-Regelschleife (DLL).** Drei Korrelatoren: Early (½ Chip früher), Prompt
und Late (½ Chip später). Liegt die Kopie richtig, sind |E| und |L| gleich
groß. Der Diskriminator (|E|−|L|)/(|E|+|L|) liefert den Codefehler in Chips.
Die DLL wird vom Träger gestützt (Code-Doppler = Träger-Doppler / 1540) und
kann deshalb sehr schmalbandig sein (0,5 Hz).

**Träger-Regelschleife.** Ein Kanal durchläuft drei Phasen:

| Phase | Dauer | Was passiert |
|---|---|---|
| FLL-Einschwingen | 0,25 s | Frequenzregelung (10 Hz), zieht den Startfehler bis ±250 Hz heran |
| Bitsuche | ≈1 s | FLL (3 Hz). Bitwechsel erscheinen als 180°-Phasensprung zwischen zwei Millisekunden; ihr Histogramm über die 20 Positionen eines Bits zeigt die Bitgrenze |
| PLL-Betrieb | Rest | Costas-PLL (8 Hz) mit **10 ms kohärenter Integration innerhalb eines Bits**, schwache FLL-Stützung, Falsch-Lock-Detektor |

Die 10 ms kohärente Integration bringt der PLL 10 dB mehr Signal-Rausch-Abstand
als 1 ms. Ohne sie verliert die PLL Satelliten unter etwa 33 dB-Hz.
Bei 10 ms Integration gibt es eine Falle: Bei genau ±50 Hz Fehler dreht sich die Phase pro
Block um 180°, was der Costas-Diskriminator nicht bemerkt. Deshalb mittelt der
Falsch-Lock-Detektor die eindeutigen 1-ms-Phasenschritte über 200 ms und
korrigiert eine Abweichung über 20 Hz sprunghaft.

Ist die PLL eingerastet, steckt die Signalenergie in I_P (Q_P ≈ 0). Das
Vorzeichen von I_P zeigt die Navigationsbits (50 bit/s). Es bleibt eine
180°-Mehrdeutigkeit, die Stufe 3 über die Präambel auflöst.

**Messgrößen.** C/N0 nach der Momenten-Methode, Lock-Indikator cos 2Δφ aus
kohärenten Summen (1 = perfekt), Doppler-Rate. Für jede Codeperiode wird das
gebrochene Sample gespeichert, an dem Chip 0 eintrifft.

## Bedienung

Oberfläche: Reiter **3 · Tracking** → „Satelliten verfolgen“. Die Startwerte
kommen aus Reiter 2. Fehlt dort ein Ergebnis, sucht das Tracking selbst.

```bash
gpslab acq   ~/gps_l1.bin --nachsuche 400 --json ergebnisse/acq.json
gpslab track ~/gps_l1.bin --acq ergebnisse/acq.json --npz ergebnisse/spur.npz --plot
gpslab trackplot ergebnisse/spur.npz --kanal 13      # Detailansicht eines Kanals
```

| Option | Standard | Bedeutung |
|---|---|---|
| `--acq JSON` | – | Startwerte; ohne Angabe wird erst gesucht (mit Nachsuche 400 ms) |
| `--prn` | gefundene | nur bestimmte Satelliten |
| `--dauer` | alles | verfolgte Zeit [s] |
| `--koh-ms` | 10 | kohärente Integration im PLL-Betrieb (1, 2, 4, 5, 10, 20) |
| `--bn-pll` / `--bn-fll` / `--bn-dll` | 8 / 1 / 0,5 | Bandbreiten [Hz] |
| `--korrelatorabstand` | 1 | Early–Late-Abstand [Chips] |
| `--prozesse` | Kerne | parallele Kanäle |
| `--npz DATEI` | – | Spuren speichern (Übergabe an Stufe 3) |

Laufzeit: etwa 0,07 ms Rechenzeit pro Kanal und Millisekunde Signal, also etwa
15-mal schneller als Echtzeit je Kern. Kanäle laufen parallel.

## Beispiel: echte Aufnahme

```
$ gpslab track ~/gps_l1.bin --acq ergebnisse/acq.json
 PRN  Dauer[s]  Bitgrenze  PLL ab[s]  C/N0[dB-Hz]  Lock-Anteil  Doppler Start→Ende [Hz]  Rate[Hz/s]  Status
  10      9.90          7       1.25         35.7       100.0 %       -2323 →    -2312       -0.35  verfolgt
  13      9.90         15       1.25         33.2        97.6 %       +1051 →    +1072       -0.30  verfolgt
  23      9.90          8       1.25         39.6       100.0 %       -3726 →    -3763       -0.02  verfolgt
  25      9.90          3       1.25         34.4       100.0 %       +2833 →    +2760       -0.08  verfolgt
```

Alle vier Satelliten bleiben über die volle Aufnahme eingerastet, auch der
schwache PRN 13 (33 dB-Hz). In den 10-ms-Summen der Kanalansicht sind die
beiden Bit-Wolken auf der I-Achse klar getrennt.

## Tests

`tests/test_tracking.py` prüft mit synthetischen Signalen (45, 35 und 31 dB-Hz,
Doppler-Rate 0,8 Hz/s, Startfehler +60 Hz / +0,2 Chips):

- die Bitgrenze,
- den Codefehler (< 0,03 Chips) und den Frequenzfehler (< 0,5 Hz),
- die fehlerfreien Navigationsbits,
- C/N0 (±1,5 dB) und Doppler-Rate,
- die Verlusterkennung ohne Signal,
- parallele Kanäle sowie Speichern und Laden.

Grenze: Unter etwa 29 dB-Hz rastet die PLL nicht mehr zuverlässig ein.
