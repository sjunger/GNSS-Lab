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
| 5 | Hand-over to the guard of stage 6 during a GNSS live run | open |

Receive only. Synthetic signals are only ever written to files, never transmitted.

```bash
gnsslab aircraft                                  # live with the HackRF
gnsslab aircraft --serial 1234abcd --place LAT,LON  # one of several HackRFs, with distances
gnsslab aircraft FILE                             # recording: 4 MS/s at 1090 MHz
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
aircraft needed. The result is shown; it does not reach the guard yet.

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
