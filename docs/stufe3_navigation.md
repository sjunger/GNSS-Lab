# Stufe 3 – Navigationsnachricht

## Theorie in Kürze

Jeder Satellit sendet mit 50 bit/s eine Navigationsnachricht. Ein Bit dauert
20 Codeperioden (20 ms). Das Tracking liefert dafür im PLL-Betrieb Prompt-I-Werte,
deren Vorzeichen die Bits trägt. Stufe 3 macht daraus Zeit- und Bahndaten.

**Aufbau (IS-GPS-200).** Die Nachricht besteht aus Subframes zu 300 Bit (6 s).
Jeder Subframe hat 10 Wörter zu 30 Bit: 24 Datenbits und 6 Paritätsbits.

| Teil | Inhalt |
|---|---|
| Wort 1 (TLM) | Präambel `10001011`, Telemetrie |
| Wort 2 (HOW) | TOW-Zähler (Sendezeit des **nächsten** Subframes in 6-s-Schritten), Subframe-Nummer 1–5 |
| Subframe 1 | GPS-Woche (10 Bit), Gesundheit, Genauigkeit, Uhrkorrektur a_f0/a_f1/a_f2, t_oc, Gruppenlaufzeit T_GD |
| Subframe 2 und 3 | Ephemeriden: Bahnelemente (√A, e, i₀, Ω₀, ω, M₀, …) und Korrekturen, Bezugszeit t_oe |
| Subframe 4 und 5 | 25 Seiten im Wechsel: Almanach, Ionosphäre/UTC (Seite 18 von Subframe 4), Zustand |

Subframe 1, 2 und 3 zusammen dauern 18 s. Je nach Startpunkt braucht es bis zu
30 s, bis alle drei einmal vollständig empfangen sind.

## Ablauf

1. **Bits bilden.** Ab der Bitgrenze aus Stufe 2 werden je 20 Prompt-I-Werte
   summiert, nur im PLL-Betrieb. Zu jedem Bit wird das Sample gespeichert, an
   dem seine erste Codeperiode beginnt.
2. **Präambel suchen.** Gesucht wird `10001011` und die invertierte Form
   `01110100`, denn die Costas-PLL rastet um 180° mehrdeutig ein. Die Präambel
   kommt in Zufallsdaten etwa alle 128 Bit vor. Ein Treffer zählt deshalb nur,
   wenn TLM und HOW die Paritätsprüfung bestehen und die Subframe-Nummer gültig
   ist.
3. **Parität prüfen.** Für jedes Wort gelten die Hamming-Gleichungen aus
   IS-GPS-200, Tabelle 20-XIV. Die letzten beiden Bits des Vorgängerworts
   (D29\*, D30\*) gehen mit ein. Ist D30\* gesetzt, sind die Datenbits des Worts
   invertiert übertragen. Das macht die Prüfung unabhängig von der
   PLL-Polarität. Ein einzelner Bitfehler fällt immer auf.
4. **Raster fortsetzen.** Steht ein Subframe fest, wird 300 Bit davor und
   dahinter weitergesucht. Dort genügt ein gültiges HOW, dessen Nummer und TOW
   zum Nachbarn passen. So bleibt ein Subframe erhalten, dessen Präambel einen
   Bitfehler hat. Das kommt in deiner Aufnahme direkt nach dem Einrasten vor.
5. **Felder lesen.** Bitpositionen, Vorzeichen und Skalierungen stehen in einer
   Feldtabelle in `navigation.py`. Dekoder und Kodierer nutzen dieselbe Tabelle.
   Winkel werden von Halbkreisen in Radiant umgerechnet. Felder werden auch aus
   unvollständigen Subframes gelesen, wenn ihre Wörter die Parität bestehen.
   So steht die GPS-Woche schon nach Wort 3 von Subframe 1 fest.
6. **Ephemeride zusammenstellen.** Gesucht wird der neueste Satz aus Subframe
   1, 2 und 3 mit IODC (untere 8 Bit) = IODE = IODE.
7. **Woche auflösen.** Die Woche hat nur 10 Bit und läuft alle 1024 Wochen
   über, zuletzt im April 2019. Gewählt wird die volle Woche, die der
   Änderungszeit der Aufnahmedatei am nächsten liegt.

**Zeitmarke.** Für jeden Satelliten gibt es ein Paar aus Sample und GPS-Sendezeit
am Beginn des ersten gefundenen Subframes. Zusammen mit den Codeperioden aus dem
Tracking ergibt das in Stufe 4 die Sendezeit jedes Samples, daraus folgen die
Pseudoentfernungen.

**Uhrkorrektur.** Der Uhrfehler des Satelliten zur Sendezeit t ist

```
Δt_SV = a_f0 + a_f1·(t − t_oc) + a_f2·(t − t_oc)² + Δt_r − T_GD
Δt_r  = F·e·√A·sin E          (relativistisch, F = −4,442807633·10⁻¹⁰ s/√m)
```

Die exzentrische Anomalie E kommt aus der Kepler-Gleichung M = E − e·sin E.
Für L1-Empfänger wird T_GD abgezogen.

## Ergebnis mit `gps_l1.bin` (10 s, Fenster SW/W/NW)

```
 PRN   Bits  Subframes  Wörter ok  Woche  erste Sendezeit
  10    431  5 1*           14/14   2448  2026-12-09 11:30:24 GPS
  13    432  5* 1*          13/14   2448  2026-12-09 11:30:24 GPS
  23    431  5 1*           14/14   2448  2026-12-09 11:30:24 GPS
  25    431  5 1*           14/14   2448  2026-12-09 11:30:24 GPS
```

* Alle vier Satelliten liefern einen vollständigen Subframe 5 (Almanachseite
  von SV 21) und die ersten 4 Wörter von Subframe 1. Die Aufnahme endet dort.
* 55 von 56 Wörtern bestehen die Parität. Der eine Fehler ist das TLM-Wort von
  PRN 13: Zwei Bits direkt nach dem Einrasten der PLL waren schwach und eines
  davon falsch. Das HOW war in Ordnung, der Subframe wurde über das Raster
  gefunden.
* GPS-Woche 2448 und TOW 300624 s ergeben Mittwoch, 09.12.2026, 11:30:24
  GPS-Zeit. Die UTC-Zeit liegt 18 s früher (Schaltsekunden).
* Die Sendezeit 300624 s kommt bei den vier Satelliten an Samples an, die bis
  zu 12,7 ms auseinanderliegen. Das entspricht Laufwegunterschieden bis etwa
  3800 km. Daraus werden in Stufe 4 die Pseudoentfernungen.
* **10 s reichen nicht für Ephemeriden.** Für Stufe 4 wird eine Aufnahme von
  mindestens 40 s gebraucht, besser 60 s (bei 4 MS/s 480 MB):

```bash
hackrf_transfer -r gps_l1_60s.bin -f 1575420000 -s 4000000 -a 0 -l 32 -g 30 -p 1 -n 240000000
```

## Kommandozeile

```bash
gpslab nav ~/gps_l1.bin                                   # sucht, verfolgt und dekodiert
gpslab nav ~/gps_l1.bin --spur ergebnisse/spur.npz        # gespeicherte Spuren verwenden
gpslab nav ~/gps_l1.bin --json ergebnisse/nav.json --bild ergebnisse/nav.png
```

`--json` speichert je Satellit alle Subframes mit Paritätsergebnis und
Feldern, Woche, Zeitmarke, Ephemeride und Ionosphäre/UTC. Das ist die
Übergabe an Stufe 4. Die Tracking-Optionen (`--prn`, `--dauer`, `--bn-pll`, …)
gelten wie bei `gpslab track`.

Synthetische Aufnahmen enthalten jetzt eine echte Navigationsnachricht mit
Parität, TOW und Beispiel-Ephemeriden. `gpslab nav` vergleicht automatisch
mit den Sollwerten:

```bash
gpslab synth syn.bin --dauer 25 --fs 2e6 --tow 300626   # Subframe 1 ab 4 s
gpslab nav syn.bin --fs 2e6
```

`--tow` legt die Sendezeit am Dateianfang fest, `--woche` die GPS-Woche,
`--zufallsbits` schaltet zurück auf Zufallsbits. Der Kodierer füllt Subframe 4
immer mit Seite 18 (Ionosphäre/UTC) und Subframe 5 mit einer Almanachseite mit
Zufallsinhalt. Echte Almanache werden nicht erzeugt.

## Oberfläche

Reiter **4 · Navigation**:

* **Tabelle:** Subframes je Satellit, Wörter mit gültiger Parität, Woche und
  erste Sendezeit.
* **Grafik:** Bitstrom mit farbig markierten Subframes. Wörter mit
  Paritätsfehler sind rot.
* **Baumansicht:** Zeitmarke, Ephemeride mit Uhrkorrektur und alle Felder
  jedes Subframes.

Gibt es noch kein Tracking-Ergebnis, laufen Satellitensuche und Tracking
automatisch vorher. Über *Datei → Testsignal erzeugen* entsteht wahlweise eine
Aufnahme mit echter Navigationsnachricht. Subframe 1 beginnt dort nach 2 s;
für eine vollständige Ephemeride mindestens 21 s Dauer wählen.

## Tests

`tests/test_navigation.py`:

* **Echter Prüfvektor:** Ein Subframe aus deiner Aufnahme, normal und
  invertiert. Er prüft die Paritätstabelle unabhängig vom eigenen Kodierer.
* **Parität:** Jeder Einzelbitfehler wird erkannt. Ein invertiertes Wort samt
  Vorgängerbits liefert dieselben Daten.
* **Rundreise:** Alle Felder von Subframe 1–3 und Seite 18 werden kodiert und
  wieder gelesen, bis auf die Quantisierung genau.
* **Gestörter Bitstrom:** Bei invertierter Polarität, gestörter Präambel und
  einem Bitfehler in einem Datenwort werden die Subframes gefunden, die
  Ephemeride vollständig und die Fehler richtig gezählt.
* **Keine Fehltreffer:** In 3000 Zufallsbits wird kein Subframe gefunden.
* **Woche und Uhr:** Wochenüberlauf, Kepler-Gleichung, Uhrkorrektur und
  Wochenwechsel.
* **Ende zu Ende:** Signal erzeugen, verfolgen, dekodieren (22 s, 2 MS/s,
  36 und 40 dB-Hz). Die Ephemeride ist vollständig. Am Sample der Zeitmarke
  beginnt beim Generator genau das Bit, das zur angegebenen Sendezeit
  gesendet wurde (auf 0,05 Chips genau).
