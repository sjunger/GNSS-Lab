# Stufe 4 – Positionsbestimmung

## Theorie in Kürze

**Pseudoentfernung.** Das Tracking (Stufe 2) liefert für jede Codeperiode das
Sample, an dem sie eintrifft. Die Navigationsnachricht (Stufe 3) liefert für
eine dieser Codeperioden die Sendezeit nach der Satellitenuhr. Jede
Codeperiode dauert genau 1 ms Satellitenzeit. Damit ist für jedes Sample
bekannt, welche Satellitenzeit t_SV gerade ankommt. Zwischen zwei Codebeginnen
wird linear interpoliert, das ergibt Zentimeterauflösung.

Zu einem gemeinsamen Empfangszeitpunkt (Epoche) gilt für jeden Satelliten

```
ρ = c·(t_Empf − t_SV) = |r_Sat − r_Empf| + b − c·Δt_SV + I + T
```

| Größe | Bedeutung | Quelle |
|---|---|---|
| r_Sat | Satellitenposition zur Sendezeit | Ephemeride, IS-GPS-200 Tab. 20-IV |
| b | Uhrfehler des Empfängers in Metern | unbekannt, wird mitgeschätzt |
| Δt_SV | Satellitenuhr inkl. Relativistik und T_GD | Subframe 1 (Stufe 3) |
| I | Ionosphäre, 2 … 30 m | Klobuchar-Modell (Subframe 4, Seite 18) |
| T | Troposphäre, 2,5 m im Zenit, ≈ 25 m bei 5° | 2,47 m / (sin E + 0,0121) |

Dazu kommt der Sagnac-Effekt. Während das Signal ≈ 70 ms unterwegs ist, dreht
sich die Erde ein Stück weiter. Die Satellitenposition wird deshalb um
ω_E·Laufzeit gedreht, das macht bis zu 30 m aus.

**Lösung.** Vier Unbekannte (x, y, z, b), also braucht es mindestens 4
Satelliten. Gelöst wird linearisiert nach kleinsten Quadraten (Gauß-Newton),
Start im Erdmittelpunkt, Konvergenz nach 5 bis 7 Schritten. Satelliten unter
der Elevationsmaske werden verworfen. Bei mehr als 4 Satelliten fliegt ein
grober Ausreißer (Residuum > 300 m) heraus.

**DOP.** (HᵀH)⁻¹ beschreibt, wie stark Messfehler in die Position eingehen.
Die Diagonale wird im lokalen Ost-Nord-Oben-System ausgewertet:

| Wert | bezieht sich auf |
|---|---|
| HDOP | horizontal |
| VDOP | Höhe |
| PDOP | 3D |
| TDOP | Uhr |
| GDOP | alles zusammen |

Stehen alle Satelliten auf einer Himmelsseite, wird der DOP groß.

**Empfängeruhr.** Die Empfängerzeit wird am Anfang willkürlich gesetzt, 70 ms
nach der frühesten Sendezeit. Den wahren Fehler bestimmt die Lösung. Seine
Änderung über die Zeit ist der Gangfehler des Quarzes (Drift in ppm).

**Doppler-Kontrolle.** Mit bekannter Position folgt der Doppler jedes
Satelliten aus seiner Bahn. Die gemessenen Trägerfrequenzen weichen davon um
−ε·f_L1 ab, wobei ε der Quarzfehler des Empfängers ist, für alle Satelliten
gleich. Stimmt dieses ε mit der Uhrdrift aus den Pseudoentfernungen überein,
passen Position, Bahnen, Codemessung und Trägermessung zusammen. Die beiden
Wege sind voneinander unabhängig.

**Plausibilitätsprüfung.** Geprüft werden:

- der Abstand zur Mitte des Referenz-Locators (Standard JO31jf) und ob die
  Position im Feld liegt,
- die Höhe,
- die Residuen,
- der PDOP,
- die Uhrdrift,
- die Doppler-Kontrolle.

**Locator.** Maidenhead mit 8 Zeichen, die letzten beiden Ziffern ≈ 580 m × 460 m.

## Ergebnis mit `gps_l1_60s.bin` (60 s, 09.12.2026, 14:55 UTC)

```
Position (Mittel über 59 Epochen):
  Breite 51.227728°  Länge 6.792852°  Höhe 99.8 m über Ellipsoid
  Locator JO31jf54
  Streuung Ost 6.5 m, Nord 8.2 m, Höhe 11.1 m
  DOP: GDOP 4.4  PDOP 3.7  HDOP 2.8  VDOP 2.5  TDOP 2.3
  Zeit: 2026-12-09 14:55:17 GPS = 2026-12-09 14:54:59 UTC
  Empfängeruhr: Drift +0.354 ppm

Doppler-Kontrolle: alle 5 Satelliten −544,1 ± 0,1 Hz → Quarz +0,345 ppm

  ✓ Abstand zur Mitte von JO31jf: 0.18 km (im Feld)
  ✓ Höhe 100 m über Ellipsoid
  ✓ Residuen (RMS) 1.6 m
  ✓ PDOP 3.7
  ✓ Empfängeruhr-Drift +0.354 ppm
  ✓ Doppler-Kontrolle: Abweichung zur Uhrdrift 0.008 ppm
```

* **Satelliten:** PRN 18, 26, 28, 31 und 32 mit vollständiger Ephemeride.
  PRN 29 (29,6 dB-Hz) hatte Paritätsfehler, ihm fehlen Subframe 1 und 3.
* **Geometrie:** Die Satelliten stehen zwischen Azimut 175° und 301°, das ist
  dein Fenster nach SW/W/NW. PDOP 3,7 ist dafür ordentlich.
* **Höhe:** Die Höhe über dem Ellipsoid enthält die Geoidundulation, am
  Niederrhein etwa +47 m. 100 m über dem Ellipsoid entsprechen also etwa 53 m
  über dem Meer, mit einer Streuung von ±11 m.
* **Residuen:** Bei 5 Satelliten und 4 Unbekannten gibt es nur eine
  Überbestimmung. Alle Residuen bewegen sich deshalb gemeinsam und gehen
  gleichzeitig durch null.
* **Zwei unabhängige Wege:** Uhrdrift aus der Codemessung (+0,354 ppm) und
  Quarzfehler aus dem Träger (+0,345 ppm) stimmen auf 0,01 ppm überein.
* **Acquisition-Schätzung:** Der Versatz, den die Acquisition schätzt
  (Median der Doppler, ≈ +970 Hz), lag um ≈ 1,5 kHz daneben. Genau davor warnt
  sie ja („±1–2 kHz“). Den wahren Wert, −544 Hz, liefert erst die Position.
* **Ionosphäre:** Seite 18 war in den 60 s nicht dabei, sie kommt nur alle
  12,5 Minuten. Deshalb wird Klobuchar mit Standardwerten gerechnet. Ohne
  Atmosphärenkorrektur verschiebt sich die Lösung um ≈ 17 m, vor allem in der
  Höhe.

## Kommandozeile

```bash
gpslab pos ~/gps_l1_60s.bin                                   # sucht, verfolgt, dekodiert, löst
gpslab pos ~/gps_l1_60s.bin --spur ergebnisse/spur60.npz      # vorhandene Spuren
gpslab pos ~/gps_l1_60s.bin --json ergebnisse/pos.json --bild ergebnisse/pos.png
```

| Option | Bedeutung |
|---|---|
| `--intervall` | Epochenabstand, Standard 1 s |
| `--maske` | Elevationsmaske, Standard 5° |
| `--ohne-iono` | ohne Ionosphärenkorrektur |
| `--ohne-tropo` | ohne Troposphärenkorrektur |
| `--referenz` | Locator für die Prüfung, `''` schaltet sie ab |

Die Tracking- und Suchoptionen gelten wie bei `gpslab track`.

Die Grafik zeigt:

* die Positionswolke relativ zum Mittel mit Richtung und Entfernung zur
  Locatormitte,
* die Himmelsansicht,
* DOP und Satellitenzahl,
* die Residuen je Satellit.

**Neu bei der Satellitensuche:** Findet die schnelle Suche (20 ms) weniger als
4 Satelliten, sucht sie automatisch noch einmal mit 200 ms Integration, das ist
10 dB empfindlicher. Bei `gps_l1_60s.bin` fand die schnelle Suche nur PRN 32,
die gestufte alle 6. Abschalten lässt sich das mit `--lang-ms 0`.

## Oberfläche

Reiter **5 · Position**:

* **Ergebnis:** Koordinaten, Locator, Höhe, Streuung, DOP, GPS- und UTC-Zeit,
  Uhrdrift und die Plausibilitätsprüfung mit ✓/✗.
* **Grafiken:** Himmelsansicht, Positionswolke und Residuen.
* **Einstellungen:** Epochenabstand, Elevationsmaske, Referenz-Locator und
  Atmosphärenkorrekturen.

Fehlende Schritte (Suche, Tracking, Navigationsdaten) laufen automatisch
vorher. Mit „Ergebnis speichern …“ entsteht eine JSON-Datei mit allen Epochen.

## Synthetische Tests

`position.szenario_aus_bahnen()` erzeugt ein Signal, das zu einem Empfänger an
einem frei wählbaren Ort und zu den Beispiel-Ephemeriden passt. Für jeden
sichtbaren Satelliten wird der Verlauf der empfangenen Satellitenzeit
berechnet, einschließlich Laufzeit, Erddrehung, Satellitenuhr, Ionosphäre und
Troposphäre. Daraus folgen Codephase, Doppler, Doppler-Rate, Bitlage und
Sendezeit des ersten Bits für den Generator.

`tests/test_position.py` prüft:

* **Koordinaten und Locator:** Rundreise ECEF ↔ geografisch, Locator in beide
  Richtungen (JO31jf, JN58td, QF56).
* **Korrekturen:** Größenordnung von Klobuchar (Tag/Nacht, Elevation) und
  Troposphäre.
* **Ausgleich:** Aus exakt berechneten Messungen kommen Position (< 5 cm) und
  Uhr zurück. Der DOP wird unabhängig nachgerechnet. Ohne
  Atmosphärenkorrektur bleibt ein Fehler von einigen Metern.
* **Ausreißer und Maske:** Ein um 900 m gestörter Satellit wird verworfen, tief
  stehende fallen unter die Elevationsmaske.
* **Ende zu Ende:** Signal erzeugen (5 Satelliten, 21,5 s), verfolgen,
  dekodieren, lösen. Die Position stimmt auf < 5 m, Uhrdrift und
  Doppler-Kontrolle ergeben den eingestellten Quarzfehler von 0,5 ppm auf
  0,01 ppm, alle Prüfungen bestehen. Dasselbe läuft auch über die
  Kommandozeile.
