# Stage 20 – Own reception of aircraft (ADS-B, 1090 MHz)

Stage 11 asks online networks how good the GNSS of the aircraft around is. This
stage receives the aircraft itself: a HackRF, an antenna for 1090 MHz, no
internet. Every airliner sends its position about twice a second, unencrypted.

**Checked with synthetic signals and with published real messages only. The
first reception with an antenna is still to come.**

| Step | Content | Status |
|---|---|---|
| 1 | Demodulator, CRC, contents of the messages, positions | done (synthetic) |
| 2 | Command line, recording and live with a reading process of its own | done (stand-in for the HackRF) |
| 3 | User interface: tab *7 · Aircraft* with map and table | done (synthetic) |
| 4 | First reception with a HackRF | open |
| 5 | Hand-over to the guard of stage 6 during a GNSS live run | done (synthetic), live run open |

Receive only. Synthetic signals are only ever written to files, never transmitted.

```bash
gnsslab aircraft                                  # live with the HackRF
gnsslab aircraft --serial 1234abcd --place LAT,LON  # one of several HackRFs, with distances
gnsslab aircraft FILE                             # recording: 4 MS/s at 1090 MHz
gnsslab live --serial 5678ef01 --aircraft 1234abcd  # GNSS with one HackRF, aircraft with another
gnsslab aircraft --synth FILE --duration 30       # synthetic aircraft as a file
```

## What is needed

* A HackRF of its own while GNSS is received with another one.
* An antenna for 1090 MHz; for first tries a wire of 6.9 cm (a quarter
  wavelength) upright on the centre contact. Aircraft are seen only in direct
  line of sight, so a window or better a roof decides how far it reaches.
* A preamplifier with filter helps a lot (e.g. Nooelec SAWbird+ ADS-B). **Its
  supply:** the HackRF gives at most 50 mA at 3.3 V through the antenna cable.
  We found no figure for the current of the SAWbird+; it can be supplied through
  micro USB instead. The antenna power is therefore **off** here unless it is
  switched on (`--antenna-power`).
* Gain: LNA 24, VGA 30 to begin with. The status line warns when samples reach
  full scale; without a preamplifier LNA 40 and VGA 40 or more are normal.

## The first reception

* **Reach:** the blue line in the map joins the farthest position heard in every 10° of
  direction. It shows what the window or the roof lets through. It needs the place of the
  receiver.
* **Capture** (tab 7, or `--capture FILE`): also saves the samples, 480 MB per minute, so that
  the same minutes can be evaluated again later.
* **Unreadable messages:** the status line gives the share of clear ADS-B messages (preamble ten times
  above its surroundings) that could not be read. Mostly these are two at the same time. Messages
  whose first five bits are damaged too are not recognised as ADS-B and are missing in this count.

* **Compare online** (tab 7, off by default, live only): asks adsb.lol once a minute and shows the
  aircraft known there but not received here as hollow arrows. The status line gives how many of
  those above the horizon are received (horizon from the height of the aircraft, own antenna taken
  as 10 m above ground, no terrain) and the median offset of the positions; both positions are
  moved along the course to the same time. Only a place rounded to 0.5° is sent. Data ©
  adsb.lol contributors, ODbL 1.0. Checked with invented answers only so far.

* **Save paths** (tab 7, or `--kml FILE`): the paths of all aircraft of the run as a KML file for
  Google Earth and similar programs, a point every 4 s, split where nothing was heard for a minute.
  Heights are barometric (standard pressure) and shown as heights above sea level. The file lets
  one guess where the receiver stands; `*.kml` is kept out of the repository.

## Signal (`modes.py`)

Mode S: pulses at 1090 MHz, 1 Mbit/s. A preamble of four pulses of 0.5 µs, then 56
or 112 bits; a bit is a pulse in the first (1) or second half (0) of its
microsecond. Only the power counts. At 4 MS/s a pulse has two samples.

* **Preamble:** the weakest of the four pulses must have twice the mean power of
  the twelve quiet places between and after them. That lets some thousand false
  ones per second pass; the CRC sorts them out.
* **CRC:** 24 bits. One wrong bit is repaired if it is among the six least
  certain of the message and the aircraft is known already.
* **Replies to radars** (altitude, squawk) carry the address XORed into the CRC, so
  any noise would give some address. They count only for aircraft that a message
  with a full CRC has shown within the last minute.
* **Positions** (CPR) have 17 bits within a zone. An even and an odd message
  within 10 s give the position on the globe, after that each one alone. A position
  further from the last one than an aircraft can fly is dropped; if three in a
  row disagree, the old one was wrong and it begins anew. With the place of the
  receiver known, positions beyond 600 km are dropped too.

| Message | Used |
|---|---|
| Identification | call sign, category |
| Position in the air, on the ground | position, height, NIC |
| Velocity | speed and course over ground, climb rate; airspeed |
| Status, target state | NIC supplement, NACp, SIL, version |
| Emergency | squawk, kind of emergency |

## Quality of the aircraft's GNSS

NIC and NACp say how good the GNSS position of the aircraft is. The list goes in the
format of the online networks to the same assessment as in
[stage 11](stage11_adsb.md): share of aircraft with degraded GNSS, at least five
aircraft needed.

Under strong jamming many aircraft send no position at all. An aircraft that had
one and has said for 5 s that it has none any more counts as "lost" for ten
minutes, like in the online data.

## Aircraft for the guard

While GNSS is received with one HackRF, another one can receive the aircraft:
`gnsslab live --aircraft SERIAL`, or tab 7 running next to tab 6 (HackRF as the
source in both). Tab 6 and tab 1 then take a HackRF that tab 7 does not use.

* The guard gets the assessment every 10 s in its two checks *Aircraft GNSS* and
  *Aircraft positions*. As with the online data, the aircraft alone raise the
  overall light to "suspicious" at most.
* It works without a position of our own, which is just what is missing under
  jamming. (The online query needs one, for the place to ask about.)
* With the online data switched on too, the more serious of the two counts.
* When the reception ends, its last assessment does not stay.
* The reception runs in a process of its own with its own reading process, so it
  takes nothing from the tracking. If it fails, the GNSS run goes on.
* A jammer near our own antenna usually does not reach the aircraft: a quiet
  "normal" there says nothing about the own place.

## Results with synthetic signals

* 8 aircraft, 15 to 200 km away, 12 s: all found, positions within 50 m, more
  than 90 % of the messages received, no invented ones.
* Pulses 10 dB above the noise: 83 of 91 messages.
* 20 s of noise: no message.
* Computing: 10 % of a core for noise alone, 11 % with 60 aircraft.
* Messages of two aircraft that overlap are lost, as in most simple receivers.

Real messages from J. Sun, *The 1090 Megahertz Riddle*, decode to the published
values (call sign, position, both kinds of velocity).

## Privacy

The place of the receiver is optional and stays in the computer. Without it the
first aircraft is the centre of the map. A file written with `--json` contains
the positions of the aircraft; many of them together show roughly where the
receiver is.
