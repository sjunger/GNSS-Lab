# Stufe 5 – Live-Betrieb

Bis Stufe 4 wertet GPS-Lab fertige Aufnahmen aus. Im Live-Betrieb laufen
Suche, Tracking, Navigationsdaten und Position fortlaufend, während der HackRF
empfängt. Jede Sekunde kommt eine neue Position.

## Aufbau

```
hackrf_transfer -r -  ──►  Lese-Thread  ──►  Warteschlange  ──►  Ringpuffer (3 s)
                                                                    │
                       Satellitensuche (eigener Prozess) ◄──────────┤
                                                                    ▼
                                         Kanäle: Tracking blockweise (je 50 ms)
                                                                    │
                                         Navigationsdaten alle 2 s je Kanal
                                                                    │
                                         Position jede Sekunde ─► Anzeige
```

**Datenweg.** `hackrf_transfer` schreibt mit `-r -` auf die Standardausgabe.
GPS-Lab liest den Strom in Blöcken von 50 ms. Der Befehl durchläuft dieselbe
Prüfung wie bei der Aufnahme: genau ein `-r`, keine Sendeoption. Wahlweise
werden die Rohdaten nebenbei in eine Datei mitgeschnitten. Diese lässt sich
später mit den Stufen 1–4 auswerten.

**Ringpuffer.** Er hält die letzten 3 s als komplexe Samples mit absoluter
Nummerierung. Kommt die Verarbeitung nicht hinterher, verwirft der Lese-Thread
Blöcke, statt den Speicher zu füllen. Die Lücke wird mit Nullen aufgefüllt,
damit die Zeitachse stimmt. Die Anzeige meldet das als „verworfen“.

**Tracking als Zustandsmaschine.** Der Kanal aus Stufe 2 ist jetzt ein
`Kanalverfolger`. Er verarbeitet so viele Codeperioden, wie Daten da sind, und
wartet dann. Die Regelschleifen behalten dabei ihren Zustand. Gespeichert
werden nur die letzten 36 s, damit der Speicher auch bei stundenlangem Betrieb
nicht wächst. Die Datei-Auswertung (`verfolge`) benutzt dieselbe Klasse und
liefert bitgleich dieselben Ergebnisse wie vorher.

**Satellitensuche im Hintergrund.** Die Suche mit 200 ms dauert einige
Sekunden. Sie läuft deshalb in einem eigenen Prozess, das Tracking stockt
nicht.

* **Erste Suche:** 20 ms, bei weniger als 4 Funden 200 ms (wie
  `suche_gestuft`).
* **Danach:** alle 30 s mit 200 ms für alle nicht verfolgten PRN, solange
  weniger als 4 Kanäle laufen schon nach 5 s.
* **Startwerte:** Wenn ein Ergebnis eintrifft, ist sein Ausschnitt schon
  Sekunden alt. Der Codebeginn wird deshalb um ganze Codeperioden in die
  Gegenwart vorgerechnet: eine Periode dauert 1 ms / (1 + f_D/f_L1). Der
  Doppler ändert sich in dieser Zeit nur um wenige Hz, das fängt die FLL.

**Navigationsdaten.** Alle 2 s läuft je Kanal die Dekodierung aus Stufe 3 über
das gespeicherte Fenster. Gefundene Subframes werden nach TOW-Zähler gesammelt,
fehlerfreie ersetzen gestörte. Die Zeitmarke, also welche Codeperiode zu welcher
Sendezeit gehört, wird mit jedem neuen HOW-Wort aufgefrischt.

**Position.** Jede Sekunde wird mit allen Kanälen gerechnet, die Zeitmarke und
Ephemeride haben. Die Epoche liegt 0,25 s vor dem neuesten Sample, damit
C/N0 und Lock-Anzeige dort schon berechnet sind. Die Lösung ist dieselbe wie in
Stufe 4. Die Zusammenfassung mit Plausibilitätsprüfung und Doppler-Kontrolle
gilt für die letzten 30 s.

## Ephemeriden-Zwischenspeicher

Ohne Vorwissen braucht die erste Position die Subframes 1, 2 und 3 jedes
Satelliten. Sie kommen alle 30 s und dauern zusammen 18 s. Mit Einrasten sind
das 25–40 s. Echte Empfänger speichern deshalb die Bahndaten.

GPS-Lab speichert jede empfangene Ephemeride:

| System | Ort |
|---|---|
| macOS | `~/Library/Caches/GPS-Lab/ephemeriden.json` |
| Linux | `~/.cache/gpslab/ephemeriden.json` |
| Windows | `%LOCALAPPDATA%\GPS-Lab\ephemeriden.json` |

Beim nächsten Start werden Ephemeriden verwendet, deren Bezugszeit t_oe
höchstens 2 h entfernt ist. Dann genügt für die erste Position die Zeitmarke
aus dem nächsten HOW-Wort, das alle 6 s kommt. Sobald eine frische Ephemeride
empfangen wird, ersetzt sie die gespeicherte.

Bei der Wiedergabe von Aufnahmen bleibt der Speicher aus. Synthetische Signale
haben erfundene Bahnen und dürfen nie in einen echten Empfang geraten.

## Ergebnisse

**Echte Aufnahme `gps_l1_60s.bin` in Echtzeit wiedergegeben** (4 MS/s, 6 Kanäle):

* **Rechenlast:** 40 % eines Kerns, nichts verworfen. Die Satellitensuche
  läuft zusätzlich in ihrem eigenen Prozess.
* **Suche:** nach 4,7 s alle 6 Satelliten, PRN 18, 26, 28, 29, 31 und 32.
* **Zeitmarken:** nach 10,7 s aus Subframe 5.
* **Ephemeriden:** nach 32,7 s. PRN 29 bleibt zu schwach für eine
  vollständige Ephemeride.
* **Erste Position:** nach 32,8 s, danach jede Sekunde im Locator JO31jf54.
  Alle Plausibilitätsprüfungen bestehen. Uhrdrift und Doppler-Kontrolle
  stimmen auf 0,01 ppm überein.

**Synthetisches Signal** (5 Satelliten, 2 MS/s):

| | Kaltstart | Warmstart mit Zwischenspeicher |
|---|---|---|
| Erste Position | 22,8 s | 6,8 s |
| Lösungen in 26 s | 3 | 19 |
| Positionsfehler | 1–5 m | 1–5 m |

## Kommandozeile

```bash
gpslab live                                     # HackRF, LNA 32 dB, VGA 30 dB, Antennenspeisung an
gpslab live --mitschnitt ~/gps_live.bin         # Rohdaten zusätzlich speichern
gpslab live --dauer 300 --json live.json        # 5 Minuten, Lösungen speichern
gpslab live --datei ~/gps_l1_60s.bin            # Aufnahme in Echtzeit wiedergeben
gpslab live --datei ~/gps_l1_60s.bin --tempo 0  # so schnell wie möglich
```

Jede Sekunde erscheint eine Statuszeile:

```
  45.0 s | -34 dBFS | Last 41 % | Kanäle 18*(36) 26*(35) 28*(31) 29(33) 31*(36) 32*(35) | 51.227707° 6.792795° 118 m JO31jf54 PDOP 3.7 14:55:43 UTC
```

Ein `*` markiert Satelliten, die in die Lösung eingehen, die Zahl in Klammern
ist C/N0 in dB-Hz. Ereignisse wie neue Satelliten, Zeitmarken, Ephemeriden
oder Verluste stehen als eigene Zeilen dazwischen. Strg+C beendet den Lauf und
gibt eine Zusammenfassung aus.

| Option | Bedeutung |
|---|---|
| `--lna`, `--vga`, `--verstaerker`, `--ohne-antennenspeisung` | wie bei `gpslab aufnahme` |
| `--intervall` | Abstand der Positionen |
| `--maske` | Elevationsmaske |
| `--ohne-iono`, `--ohne-tropo` | Atmosphärenkorrekturen abschalten |
| `--referenz` | Locator für die Prüfung |
| `--speicher DATEI` | anderer Ort für den Zwischenspeicher |
| `--ohne-speicher` | Zwischenspeicher nicht verwenden |
| `--takt` | Abstand der Statuszeilen |

## Oberfläche

Reiter **6 · Live**:

* **Bedienung:** Quelle wählen (HackRF oder Wiedergabe in Echtzeit bzw. so
  schnell wie möglich), dann Start/Stopp. Die HackRF-Verstärkung kommt aus
  Reiter 1. Elevationsmaske, Referenz-Locator und Atmosphärenkorrekturen
  kommen aus Reiter 5.
* **Statuszeile:** Laufzeit, Pegel, Rechenlast und verworfene Daten.
* **Position:** groß angezeigt mit Locator, Höhe und UTC-Zeit, dazu das
  gleitende Mittel und die Plausibilitätsprüfung.
* **Kanaltabelle:** Zustand (Einschwingen, Bitsuche, PLL, Ephemeride, bereit),
  C/N0, Doppler, Lock, Subframes, Herkunft der Ephemeride, Azimut, Elevation
  und Residuum.
* **Himmelsansicht:** blau benutzt, grau ohne Ephemeride, rot verworfen.
* **Positionswolke:** die letzten 10 Minuten relativ zum gleitenden Mittel.
* **Protokoll:** die Ereignisse.

## Tests

`tests/test_live.py` prüft:

* **Ringpuffer:** Umlauf, Lücken, Zugriff auf verworfene Daten.
* **Befehl:** HackRF-Befehl ohne Längenbegrenzung, weiterhin nur Empfang.
* **Zwischenspeicher:** Speichern, Laden und das 2-h-Fenster.
* **Stückweises Tracking:** blockweise mit 2-s-Speicherfenster dieselben Werte
  wie am Stück.
* **Ende zu Ende über die Kommandozeile:** synthetisches Signal mit 25 s.
  Kaltstart: erste Position nach etwa 23 s, Fehler unter 10 m. Danach
  Warmstart aus dem Zwischenspeicher: erste Position unter 9 s, mindestens 15
  Lösungen, Uhrdrift und Doppler-Kontrolle 0,5 ppm, alle Prüfungen bestehen.
* **HackRF-Quelle:** Ein Ersatzprogramm gibt eine Datei auf die
  Standardausgabe aus. Geprüft werden Samples, Pegel aus den Statuszeilen und
  der Mitschnitt.

Der Oberflächentest spielt eine Aufnahme im Live-Reiter ab.

## Satellitenverluste und Diagnose

Ein Kanal wird aufgegeben, wenn er zu lange schwach ist: C/N0 unter 24 dB-Hz
oder Lock-Indikator unter 0,3. Im Live-Betrieb liegt die Grenze bei 4 s, bei
Dateien bei 2 s.

* **Zähler:** Schwache 200-ms-Fenster zählen hoch, gute doppelt so schnell
  wieder herunter. Auf reinem Rauschen streut die C/N0-Schätzung um
  24–26 dB-Hz, also um die Schwelle. Bisher setzte ein einzelnes „gutes“
  Fenster den Zähler zurück, und ein Kanal ohne Signal konnte endlos
  weiterlaufen.
* **Verlustmeldung:** Sie nennt C/N0 kurz vor dem Verlust und davor sowie den
  Pegel, zum Beispiel „PRN 16: verloren nach 210.4 s (C/N0 zuletzt 22, davor
  30 dB-Hz; Pegel −29.5 dBFS)“.
* **Mehrere Verluste:** Gehen drei oder mehr Satelliten innerhalb von 15 s
  verloren, folgt ein Hinweis auf Störung oder Abschattung am Empfänger.
  Satelliten laufen aus dem Bild nacheinander hinaus, nicht gleichzeitig.
* **Pegel:** Ändert er sich um 3 dB oder mehr, erscheint eine Meldung. Mehr
  Leistung bei schlechterem C/N0 deutet auf einen Störer.
* **Nachsuche:** Nach einem Verlust sucht GPS-Lab schon nach 1 s wieder.
* **Veraltete Position:** Die Anzeige kennzeichnet sie als „Letzte Position vor
  … s“. Die GPS-Woche bleibt gemerkt, die Uhrzeit wird auch ohne Woche richtig
  angezeigt.

## Grenzen

* Geprüft ist bisher nur die Wiedergabe von Aufnahmen. Der Betrieb mit dem
  angeschlossenen HackRF ist noch nicht ausprobiert, das ist der nächste
  Schritt mit deiner Antenne.
* Die Rechenlast steigt mit der Kanalzahl: etwa 7 % eines Kerns je Kanal bei
  4 MS/s. Mit 2 MS/s halbiert sie sich, bei etwas geringerer Genauigkeit.
* Die Nachsuche prüft alle nicht verfolgten PRN. Eine Vorhersage aus dem
  Almanach (welche Satelliten über dem Horizont stehen) würde sie
  beschleunigen.
