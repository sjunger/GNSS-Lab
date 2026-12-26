# Stage 6A – Guard against jamming and spoofing

GPS signals arrive on the ground at about −130 dBm, i.e. below the noise.
That makes them easy to **jam**: a transmitter drowns them out. They can also
be **spoofed**: a transmitter imitates them and so fakes position or time. The
guard continuously checks whether what is received fits real satellites.

It runs in live operation (`gnsslab live`, tab **6 · Live**) and can be applied
to recordings with `gnsslab guard`.

> **Receive only.** `gnsslab synth` generates the jamming and spoofing signals
> for tests as files only. They are never transmitted. Transmitting them
> would be illegal anyway.

## Checks

Every check has three levels: **normal**, **suspicious** and **alarm**.
A level only drops after nothing has been noticed for 10 s. Short outliers
therefore do not make the display flicker. The column “Highest” shows what
happened in between.

### Jamming

| Check | What it detects | suspicious / alarm |
|---|---|---|
| Level | total power rises compared to the first 10 s (broadband jammer) | +3 / +6 dB |
| Spectrum | narrow line that was not present in the first 10 s (continuous wave) | +10 / +20 dB above the reference |
| Common C/N0 | C/N0 of all satellites drops at the same time (median of the drops); judged only with ≥ 3 satellites | 4 / 8 dB |
| Satellite losses | 3 satellites lost within 15 s | suspicious |

Level and spectrum together distinguish a jammer from shadowing. A jammer
**raises** the power and lowers the C/N0. Shadowing, e.g. a person in front of
the window, only lowers the C/N0. The findings say so.

About the spectrum: the HackRF has its own fixed lines. In the recordings so
far they are at +213, −86 and +910 kHz, about 10 dB above the noise. The guard
therefore compares with the spectrum of the first 10 s and only reports
**new** lines. A line more than 25 dB above the median is always reported.

### Spoofing

| Check | What it detects | suspicious / alarm |
|---|---|---|
| Double peaks | second correlation peak of the same PRN at another code phase | z ≥ 9 / at most 6 dB weaker |
| C/N0 pattern | above 53 dB-Hz, or all ≥ 4 satellites almost equally strong (< 0.5 dB spread above 40 dB-Hz) | suspicious |
| Distance to reference | position far from the locator (setting “reference”) | 10 / 50 km |
| Position jump | 3 solutions in a row further from the median of the last 60 s than 300 m, or 15 m × PDOP with weak geometry | alarm |
| Receiver clock | clock error deviates from the linear prediction | 1 km (3.3 µs) / 10 km |
| Doppler/orbit | measured Dopplers do not fit position and orbits (stage 4) | spread 30 / 80 Hz |
| Time/computer clock | GPS time against the computer clock at the first sample | 5 / 30 s |
| Ephemeris | received ephemeris deviates from the cache, or semi-major axis and eccentricity fit no real orbit (also the eccentric one of Galileo E14/E18) | 200 m / 5 km |
| OSNMA | Galileo TESLA key, root key signature or tags do not check out (stage 6B step 6); wrong tags of a satellite that flags itself out of service are only a note | wrong tag / wrong key, ≥ 3 wrong tags |
| Stationary antenna | with *Fixed antenna* / `--stationary`: the position leaves its anchor or drifts (stage 13) | 30 / 60 m, 0.5 / 1.5 m/s |
| Second band | positions of a second band of the same antenna (`--second-band`) differ (stage 13) | 20 / 50 m |
| Same satellite, two bands | two HackRFs: a GPS satellite on L1 and on L2C/L5 disagrees in range or range rate, three epochs in a row (stage 16) | 40 / 100 m, 8 / 20 m/s |

**Ephemeris findings decay:** the ephemeris check only runs when a data set
arrives, at most every 30 s per satellite and often minutes apart. Other
checks run every second and lower their level after 10 s without a finding.
An ephemeris finding would stay until the next comparison with the cache –
in the live test of 10 December 2026 until the end of the run. It is
therefore lowered after 120 s without a new finding ("no new finding for
120 s (last: …)"); the summary of the run still shows the highest level.

**Position jump and geometry:** a single-epoch position scatters by about
PDOP × range error. With weak geometry the positions of the last 60 s can
therefore be far off themselves. In the live test of 10 December 2026 the
first fix had 4 satellites and PDOP 52 and lay about 400 m off. When a fifth
satellite came in, the position moved by 431 m to the true location, and
the guard reported spoofing. The limit is therefore 15 m per PDOP (about
3σ at 5 m range error), at least 300 m. The larger of the PDOP of this
epoch and the median PDOP of the last 60 s counts. A spoofer moves the
position with good geometry, so there the limit stays at 300 m. The text
names the raised limit, e.g. "stable (deviation 431 m, limit 780 m at
PDOP 52)".

**Double peaks:** every 30 s the background process recomputes the
correlation surface of every tracked PRN, over 40 ms and ±4 kHz around the
tracked Doppler. This takes about 0.03 s. A real satellite produces one peak.
A spoofer transmitting next to the real signal produces a second one at
another code phase. Multipath lies within ±1.5 chips of the main peak and is
masked out. If the receiver follows the weaker of the two peaks, the finding
says so. Without a spoofer the second peak reaches at most z ≈ 5.5 in the
noise; the alarm starts at 9.

A millisecond with more than the usual power is scaled down to the median, as in
every satellite search (`docs/stage1_acquisition.md`, since 23 December 2026). Before,
one millisecond with a strong interference pulse dominated the sum, and its
noise alone could pass for a second peak: with ten times the power in 1 of 40 ms
the noise reached z ≥ 9 in 67 % of simulated searches. Such pulses are real: in an
L1 recording at the window of 21 December single milliseconds had up to eight
times the usual power. With the scaling no second peak reached z = 8 there
(60 checks of 40 ms), and the real attack below is still reported at 15 s
(PRN 22, 5 dB weaker). The two unexplained alarms of the live run of
17 December (PRN 2 and PRN 26, weak satellites) fit this cause, but there is no
recording of that run to prove it.

**C/N0 pattern:** real satellites arrive with different strengths depending on
elevation, most recently 29–36 dB-Hz here. A spoofer transmits all PRNs from
one antenna, so they are usually equally strong and often stronger than real
ones.

**Time:** in HackRF operation the guard takes the computer clock at the first
data block. For recordings it takes the time from the file name
(`gps_live_YYYYMMDD_HHMMSS.bin`, as the capture writes it) or from
`--start-time`. Otherwise the time is not checked. The computer clock must be
synchronised for this (macOS and Linux do this via NTP).

### Regional checks from aircraft (stage 11)

With online aircraft data switched on (`live --adsb`, check box *Aircraft
(online)*) the guard gets two more checks: *Aircraft GNSS (ADS-B)* – the
share of aircraft in the region reporting degraded or lost GNSS – and
*Aircraft positions (ADS-B)* – aircraft positions that cannot be genuine.
They describe the region, not the own receiver: alone they raise the
traffic light to orange at most, with the note “(aircraft in the region)”.
Details: [stage 11](stage11_adsb.md).

### Operator status (stage 12)

With `live --satstatus-online` (check box *Operator status (online)*) the
guard compares the health in each satellite's own message with the status
pages of NAVCEN (GPS) and GSC (Galileo). A satellite healthy in its signal
but not usable, in test or in commissioning for its operator is
*suspicious* – a simple spoofer generates every satellite as healthy. It
never goes beyond suspicious: the pages lag behind a return to service.
Details: [stage 12](stage12_satstatus.md).

### Consequences of jamming

A jammer also corrupts the measurements: position jumps, wrong Doppler,
equally weak C/N0. If position jump, receiver clock, Doppler/orbit or C/N0
pattern only become suspicious after a detected jamming has started, they
count as a **consequence of the jamming** and not as spoofing. The traffic
light then shows “Jamming … – measurements corrupted by it”.

### Less signal is no jammer

A jammer adds power. If the C/N0 of all satellites drops while the level falls by 3 dB or more
(`level_fall_db`), the signal path is the likely cause: antenna or cable disconnected, supply of the
preamplifier gone. The checks “Common C/N0” and “Satellite losses” then name it and stay at
“suspicious”, and the light shows “Signal weaker (antenna, cable or supply?)” instead of a jamming
alarm. Lines of the receiver itself that now stand out of the lower noise do not count as new; a line
stronger than before still does. Checked with synthetic signals only, not yet with a real antenna
unplugged.

### Data gaps are a note, not a finding

The HackRF occasionally loses a few milliseconds of samples on the USB link
without reporting it (live tests: about every 6 minutes). Every satellite
then loses its code phase at the same moment, and the receiver clock steps
by the length of the missing piece. Without special handling that looks
like jamming (clustered losses, common C/N0 drop) and like spoofing (clock
jump of several ms, Doppler/orbit off for a moment).

The receiver recognises such a gap ([stage 7](stage7_beidou.md)) and tells
the guard. The guard then applies two thresholds (`GuardParams`):

| Threshold | Default | Within it | Beyond it |
|---|---|---|---|
| `gap_grace_s` | 10 s | the satellites of the gap are back: their losses do not count | the missing ones count as normal losses |
| `gap_clock_ms` | 50 ms | the first clock step after the gap is the gap itself | the clock check judges as usual (alarm) |

While a gap is open (and 5 s after) the common-C/N0 and Doppler/orbit checks
pause. The log gets notes instead of findings, for example
“Note: data gap – 5 satellites lost the code phase at once …”,
“Note: receiver clock stepped by 3.240 ms with the data gap …” and
“Note: data gap at 482.3 s bridged – all 12 satellites back”. The live tab
shows them in grey in the status line (“2 data gaps bridged (482 s, 831 s)”),
the end of `gnsslab live` lists them. The position-jump check is not
affected: a gap moves the clock, not the position. A gap is only accepted
while the level stays unchanged – with a rising level it is a jammer.

**Signal lost before the receiver.** Live, the receiver also compares the
signal it got with the wall clock. When samples went missing before it (USB,
or the wideband split process fell behind), it reports “signal … s shorter
than the time that passed” and tells the guard at once – often a few
seconds before the satellites visibly lose their code phase. For
`lost_quiet_s` (10 s) the guard then judges no position, clock or Doppler
(the measurements are corrupted), and the next clock step may be up to the
lost time plus `gap_clock_ms`. The 60-minute live run of 13 December 2026
needed this: the split process lost 0.25–0.42 s at a time, the clock then
stepped by 75–179 ms, and clock, Doppler, distance and jump alarms followed
without any interference.

Pieces below the 0.2 s that are reported count too: live, the guard gets
the deficit of the signal against the wall clock with every block
(`wall_deficit`), and a clock step after a gap may be as long as the deficit
grew since the last step. A common C/N0 alarm of the last 6 s is withdrawn
when a gap follows – the channels fade before the receiver sees the code
phases go (second 60-min run: alarm 1.2 s before the gap).

## Traffic light

| Colour | Meaning |
|---|---|
| green | all checks normal |
| orange | at least one check suspicious |
| red | at least one alarm |

The text names the kind: “Jamming”, “Spoofing” or both. A single check proves
nothing. You can only rely on it when several checks fit together, for example
a distant position, a wrong time and double peaks.

**At the end of a live run** (`gnsslab live`) the guard lists every check: its
level now, how often it was evaluated and from when, and the highest level it
reached with its text. Checks that never had data (e.g. no second band, no
aircraft data) are named in one line. The same goes into `--json` as `"guard"`
(each check with `evaluated` and `first_t`). The live log itself only shows
changes, so a quiet check would otherwise not show that it ran at all.

## Commands

```bash
gnsslab guard RECORDING.bin [--fs 4M] [--reference JO31jf] [--start-time "2026-12-09 18:25:33"]
                           [--cache eph.json] [--save g.png] [--show] [--json finding.json]
gnsslab live [--no-guard]          # guard events in the log, traffic light in the status line
```

`gnsslab guard` plays the recording through the live receiver as fast as
possible. It prints the events and a table with the current and the highest
state of every check. The plot shows level, new lines, mean C/N0 and the
distance to the reference location over time, with the events as vertical
lines.

### Test scenarios (files only)

```bash
# continuous wave 25 dB above the noise at +200 kHz, from 12 s
gnsslab synth jam.bin --locator JO31jf --fs 2M --duration 20 --jammer cw:25:200k:12
# noise jammer +8 dB from 10 to 15 s
gnsslab synth noise.bin --locator JO31jf --fs 2M --duration 20 --jammer noise:8::10:15
# spoofer: fakes JO31nr, 48 dB-Hz, time +60 s, from the start
gnsslab synth spoof.bin --locator JO31jf --fs 2M --duration 20 --spoofer JO31nr:0:48:60
# spoofer appears only after 8 s next to the real signals
gnsslab synth later.bin --locator JO31jf --fs 2M --duration 20 --spoofer JO31nr:8:48
gnsslab guard spoof.bin --fs 2M      # without --start-time: time check off
```

`--locator` generates an orbit-consistent signal for a receiver at this
locator, with the example ephemerides from TOW `--tow`. The spoofer is a second
such signal for another location and, optionally, another time, with the same
PRNs and the same C/N0 for all. It thus corresponds to a GPS simulator with
one transmit antenna.

## Results with synthetic scenarios (2 MS/s, 5 satellites)

| Scenario | detected |
|---|---|
| no jamming, 30 s | everything normal |
| continuous wave 25 dB from 15 s | after 1 s: level +25 dB, new line +213 kHz; C/N0 −7 dB; position and Doppler disturbed (as a consequence) |
| noise jammer +9 dB from 15 s | after 1 s: level +9 dB; after 7 s: C/N0 −9 dB |
| spoofer from the start, JO31nr, +60 s | distance 59 km, time +60 s, equal C/N0, double peaks (real signal 2–3 dB weaker) |
| spoofer from 8 s | double peaks, “the weaker one is being tracked”; position still correct |

## Real attack: FGI-SpoofRepo, scenario TG_SFMC (13 December 2026)

The Finnish Geospatial Research Institute recorded a real spoofing attack on
a stationary antenna in Espoo (FGI-SpoofRepo, CC BY 4.0, 3 October 2023, see
`docs/references.md`). In TG_SFMC only L1/E1 is spoofed; the L5/E5a file of
the same front-end is genuine and serves as truth. Both files were converted
(`tools/convert_fgi_l1.py`, `tools/convert_fgi_l5.py`) and evaluated over all
389 s:

```bash
python -I tools/convert_fgi_l1.py TGS_L1_E1.dat fgi_l1.bin 389
gnsslab guard fgi_l1.bin --fs 6.5e6 --reference KP20je --start-time 1696342722
gnsslab pos fgi_l1.bin --fs 6.5e6 --system both --no-stored-drift
```

| Time | L5/E5a/B2a (genuine) | L1/E1 (spoofed) | L1 − L5 |
|---|---|---|---|
| 0–136 s | steady, spread 0.2 m | steady; the filter rejects G07, G09, G14, G18 with ±25 m | 6 m |
| 137 s | steady | jump of 70 m to the east | 68 m |
| 137–389 s | steady | a circle of about 70 m radius around the true position, one turn in about 145 s (3 m/s); residuals 2 m | 67–74 m |

The spoofer takes over GPS L1 and Galileo E1 and moves only the position;
the receiver clock against L5 stays within a few metres. What the guard
reported on L1/E1 alone:

| Check | Finding |
|---|---|
| Double peaks | 15 s **alarm**: PRN 22, second peak 5 dB weaker – the spoofer transmits long before it takes over. Later PRN 8 and PRN 5 (suspicious) |
| C/N0 pattern | from 140 s suspicious: up to 53–54 dB-Hz, repeatedly until the end |
| Position jump | normal ("stable, deviation 86 m"): the 70 m jump and the steady circle stay below 300 m |
| Distance to reference | normal: a locator square is several km wide |
| Clock, Doppler/orbit, time, ephemeris | normal – the spoofer keeps the time and orbits consistent |

Result: spoofing *suspicious*, in between *alarm*. The attack is noticed,
but the position itself raises no finding. A comparison with the genuine
L5 band (70 m against 0.2 m) or the knowledge that the antenna stands still
(3 m/s) would show it at once – stage 13 added both checks
(`docs/stage13_motion_bands.md`): with `--stationary --second-band` both
reported an alarm at 139.1 s, 2 s after the takeover, and the result was
*Spoofing – alarm*. The fixed-antenna check has been corrected since; the new
version reports the alarm at 140.1 s.

Both bands lie about 7 m east of the published reference coordinates
(L5 +7.6 m, L1 before the attack +6.5 m in a 120 s run), the atmosphere
models do not change this. Whether the reference refers to another antenna
point or GNSS-Lab has a common error is open. In the 389 s run the L1
position before the attack is 6 m west of the 120 s run of the same seconds,
with the four rejected GPS satellites; probably the spoofer signals already
present pull these channels.

## Fixed lines in the spectrum: where they come from

Checked on 23 December 2026 in ten recordings on L1, L2 and L5. A signal from
outside shows the crystal error of the HackRF: with +0.345 ppm it appears
about 540 Hz too low on L1. A line made from the HackRF's own clock has no such
offset.

| Line | Offset from the round frequency | Expected from outside | Origin |
|---|---|---|---|
| 1574.375 MHz (−1045 kHz on L1, 30 dB, 11 December) | −10 Hz, constant over 4 min | −543 Hz | the HackRF's own clock |
| 1180.000 and 1178.125 MHz (L5) | −5 Hz | −407 Hz | the HackRF's own clock |
| 1228.000 MHz (L2) | +7 Hz | −424 Hz | the HackRF's own clock |
| 1228.800 MHz (L2, 20 dB) | −390 … −430 Hz | −424 Hz | another device with an accurate clock |
| L1, a comb every 99.57 kHz (7–9 dB) | wanders by 280 Hz in 4 min | – | free-running source, e.g. a switching power supply |

None of them is a jammer. The short-lived lines that the guard reported in live
runs (L1 −800 … −845 and −1333 kHz, L5 −2380 and +4131 kHz, 10–13 dB) are in none
of the recordings; their source stays open.

## Limits

* **Reference from the first 10 s:** if a jammer is already present at the
  start, it is part of the reference. Then only the absolute line check
  (> 25 dB) reports, and the C/N0 is low from the beginning.
* **Well-made spoofer:** a spoofer that first replicates the real signals
  (code phase and Doppler aligned) and then slowly pulls away shows double
  peaks within ±1.5 chips only briefly. The guard masks those as multipath.
  It is only noticed via jumps, clock and time, if at all.
* **No antenna direction:** professional receivers detect spoofers because all
  signals come from one direction. That would need several antennas.
* **Real recordings:** the thresholds are tuned to synthetic data and to the
  recordings so far (fixed HackRF lines about 10 dB, C/N0 29–36 dB-Hz). False
  alarms in long-term operation have not been checked yet.
