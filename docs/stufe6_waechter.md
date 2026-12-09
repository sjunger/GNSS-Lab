# Stufe 6A – Wächter gegen Störung und Täuschung

GPS-Signale kommen mit etwa −130 dBm am Boden an, also unter dem Rauschen.
Deshalb lassen sie sich leicht **stören** (Jamming): ein Sender überdeckt sie.
Sie lassen sich auch **fälschen** (Spoofing): ein Sender ahmt sie nach und
täuscht so Position oder Zeit vor. Der Wächter prüft laufend, ob das
Empfangene zu echten Satelliten passt.

Er läuft im Live-Betrieb mit (`gpslab live`, Reiter **6 · Live**) und lässt
sich mit `gpslab waechter` auf Aufnahmen anwenden.

> **Nur Empfang.** Die Stör- und Spoofing-Signale für Tests erzeugt
> `gpslab synth` ausschließlich als Datei. Sie werden niemals ausgesendet.
> Das Aussenden wäre ohnehin strafbar.

## Prüfungen

Jede Prüfung hat drei Stufen: **unauffällig**, **auffällig** und **Alarm**.
Eine Stufe sinkt erst, wenn 10 s lang nichts mehr auffällt. Kurze Ausreißer
lassen die Anzeige also nicht flackern. Die Spalte „höchste“ zeigt, was
zwischendurch war.

### Störung (Jamming)

| Prüfung | Woran sie es erkennt | auffällig / Alarm |
|---|---|---|
| Pegel | Gesamtleistung steigt gegenüber den ersten 10 s (breitbandiger Störer) | +3 / +6 dB |
| Spektrum | schmale Linie, die in den ersten 10 s nicht da war (Dauerträger) | +10 / +20 dB über dem Bezug |
| C/N0 gemeinsam | C/N0 aller Satelliten fällt gleichzeitig (Median der Abfälle) | 4 / 8 dB |
| Satellitenverluste | 3 Satelliten in 15 s verloren | auffällig |

Pegel und Spektrum zusammen unterscheiden Störer von Abschattung. Ein Störer
**erhöht** die Leistung und senkt das C/N0. Eine Abschattung, etwa eine Person
vor dem Fenster, senkt nur das C/N0. Die Befunde sagen das dazu.

Zum Spektrum: Der HackRF hat eigene feste Linien. In deinen Aufnahmen liegen sie
bei +213, −86 und +910 kHz, etwa 10 dB über dem Rauschen. Deshalb vergleicht
der Wächter mit dem Spektrum der ersten 10 s und meldet nur **neue** Linien.
Eine Linie von mehr als 25 dB über dem Median meldet er immer.

### Täuschung (Spoofing)

| Prüfung | Woran sie es erkennt | auffällig / Alarm |
|---|---|---|
| Doppelte Spitzen | zweite Korrelationsspitze derselben PRN bei anderer Codephase | z ≥ 9 / höchstens 6 dB schwächer |
| C/N0-Muster | über 53 dB-Hz, oder alle ≥ 4 Satelliten fast gleich stark (< 0,5 dB Streuung bei > 40 dB-Hz) | auffällig |
| Abstand Bezugsort | Position weit vom Locator (Einstellung „Referenz“) | 10 / 50 km |
| Positionssprung | 3 Lösungen nacheinander > 300 m vom Median der letzten 60 s | Alarm |
| Empfängeruhr | Uhrfehler weicht von der linearen Vorhersage ab | 1 km (3,3 µs) / 10 km |
| Doppler/Bahn | gemessene Doppler passen nicht zu Position und Bahnen (Stufe 4) | Streuung 30 / 80 Hz |
| Zeit/Rechneruhr | GPS-Zeit gegen die Rechneruhr beim ersten Sample | 5 / 30 s |
| Bahndaten | empfangene Ephemeride weicht vom Zwischenspeicher ab oder Bahnradius unmöglich | 200 m / 5 km |

**Doppelte Spitzen:** Alle 30 s rechnet der Hintergrundprozess die
Korrelationsfläche jeder verfolgten PRN neu, über 40 ms und ±4 kHz um die
verfolgten Doppler. Dauert etwa 0,03 s. Ein echter Satellit erzeugt eine
Spitze. Ein Spoofer, der neben dem echten Signal sendet, erzeugt eine zweite
bei anderer Codephase. Mehrwegeempfang liegt innerhalb von ±1,5 Chips um die
Hauptspitze und wird ausgeblendet. Folgt der Empfänger der schwächeren der
beiden Spitzen, sagt der Befund das. Ohne Spoofer erreicht die Zweitspitze im
Rauschen höchstens z ≈ 5,5, der Alarm beginnt bei 9.

**C/N0-Muster:** Echte Satelliten kommen je nach Elevation unterschiedlich
stark an, bei dir zuletzt 29–36 dB-Hz. Ein Spoofer sendet alle PRNs aus
einer Antenne, sie sind daher meist gleich stark und oft stärker als echte.

**Zeit:** Bei HackRF-Betrieb nimmt der Wächter die Rechneruhr beim ersten
Datenblock. Bei Aufnahmen nimmt er die Zeit aus dem Dateinamen
(`gps_live_JJJJMMTT_HHMMSS.bin`, wie sie der Mitschnitt schreibt) oder aus
`--startzeit`. Sonst wird die Zeit nicht geprüft. Die Rechneruhr muss dafür
synchron laufen (macOS und Linux tun das über NTP).

### Folgen einer Störung

Ein Störer verfälscht auch die Messungen: Positionssprünge, falscher Doppler,
gleich schwaches C/N0. Werden Positionssprung, Empfängeruhr, Doppler/Bahn oder
C/N0-Muster erst nach Beginn einer erkannten Störung auffällig, gelten sie als
**Folge der Störung** und nicht als Spoofing. Die Ampel zeigt dann
„Störung … – Messungen dadurch verfälscht“.

## Ampel

| Farbe | Bedeutung |
|---|---|
| grün | alle Prüfungen unauffällig |
| orange | mindestens eine Prüfung auffällig |
| rot | mindestens ein Alarm |

Der Text nennt die Art: „Störung (Jamming)“, „Täuschung (Spoofing)“ oder
beides. Eine einzelne Prüfung beweist nichts. Verlass ist erst, wenn mehrere
Prüfungen zusammenpassen, zum Beispiel weit entfernte Position, falsche Zeit
und doppelte Spitzen.

## Befehle

```bash
gpslab waechter AUFNAHME.bin [--fs 4M] [--referenz JO31jf] [--startzeit "2026-12-09 18:25:33"]
                             [--speicher eph.json] [--grafik w.png] [--zeigen] [--json befund.json]
gpslab live [--ohne-waechter]          # Wächter-Ereignisse im Protokoll, Ampel in der Statuszeile
```

`gpslab waechter` spielt die Aufnahme so schnell wie möglich durch den
Live-Empfänger. Ausgegeben werden die Ereignisse und eine Tabelle mit dem
jetzigen und dem höchsten Stand jeder Prüfung. Die Grafik zeigt Pegel, neue
Linien, das mittlere C/N0 und den Abstand zum Bezugsort über der Zeit, mit
den Ereignissen als senkrechten Linien.

### Testszenarien (nur als Datei)

```bash
# Dauerträger 25 dB über dem Rauschen bei +200 kHz, ab 12 s
gpslab synth stoer.bin --ort JO31jf --fs 2M --dauer 20 --stoerer cw:25:200k:12
# Rauschstörer +8 dB von 10 bis 15 s
gpslab synth rausch.bin --ort JO31jf --fs 2M --dauer 20 --stoerer rauschen:8::10:15
# Spoofer: täuscht JO31nr vor, 48 dB-Hz, Zeit +60 s, von Anfang an
gpslab synth spoof.bin --ort JO31jf --fs 2M --dauer 20 --spoofer JO31nr:0:48:60
# Spoofer erscheint erst nach 8 s neben den echten Signalen
gpslab synth spaet.bin --ort JO31jf --fs 2M --dauer 20 --spoofer JO31nr:8:48
gpslab waechter spoof.bin --fs 2M      # ohne --startzeit: Zeitprüfung aus
```

`--ort` erzeugt ein bahnkonsistentes Signal für einen Empfänger an diesem
Locator, mit den Beispiel-Ephemeriden ab TOW `--tow`. Der Spoofer ist ein
zweites solches Signal für einen anderen Ort und, wahlweise, eine andere
Zeit, mit denselben PRNs und für alle gleichem C/N0. Er entspricht damit einem
GPS-Simulator mit einer Sendeantenne.

## Ergebnisse mit synthetischen Szenarien (2 MS/s, 5 Satelliten)

| Szenario | erkannt |
|---|---|
| ohne Störung, 30 s | alles unauffällig |
| Dauerträger 25 dB ab 15 s | nach 1 s: Pegel +25 dB, neue Linie +213 kHz; C/N0 −7 dB; Position und Doppler gestört (als Folge) |
| Rauschstörer +9 dB ab 15 s | nach 1 s: Pegel +9 dB; nach 7 s: C/N0 −9 dB |
| Spoofer ab Beginn, JO31nr, +60 s | Abstand 59 km, Zeit +60 s, C/N0 gleich, doppelte Spitzen (echtes Signal 2–3 dB schwächer) |
| Spoofer ab 8 s | doppelte Spitzen, „verfolgt wird die schwächere“; Position noch richtig |

## Grenzen

* **Bezug aus den ersten 10 s:** Ist ein Störer schon beim Start da, steckt er
  im Bezug. Dann meldet nur die absolute Linienprüfung (> 25 dB), und das C/N0
  ist von Anfang an niedrig.
* **Gut gemachter Spoofer:** Ein Spoofer, der die echten Signale erst
  nachbildet (Codephase und Doppler deckungsgleich) und dann langsam
  wegzieht, zeigt kurz doppelte Spitzen innerhalb von ±1,5 Chips. Die blendet
  der Wächter als Mehrwege aus. Er fällt erst über Sprünge, Uhr und Zeit auf,
  wenn überhaupt.
* **Ohne Antennenrichtung:** Profi-Empfänger erkennen Spoofer daran, dass
  alle Signale aus einer Richtung kommen. Dafür bräuchte man mehrere Antennen.
* **Echte Aufnahmen:** Die Schwellen sind an synthetischen Daten und an
  deinen bisherigen Aufnahmen ausgerichtet (feste HackRF-Linien etwa 10 dB,
  C/N0 29–36 dB-Hz). Fehlalarme im Langzeitbetrieb sind noch nicht geprüft.
