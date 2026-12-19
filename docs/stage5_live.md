# Stage 5 – Live operation

Up to stage 4 GNSS-Lab evaluates finished recordings. In live operation
search, tracking, navigation data and position run continuously while the
HackRF receives. A new position comes every second.

## Structure

```
hackrf_transfer -r -  ──►  reader process  ──►  queue  ──►  ring buffer (3 s)
                                                                │
                   satellite search (own process) ◄─────────────┤
                                                                ▼
                                     channels: tracking block by block (50 ms each)
                                                                │
                                     navigation data every 2 s per channel
                                                                │
                                     position every second ─► display
```

**Data path.** `hackrf_transfer` writes to standard output with `-r -`.
GNSS-Lab reads the stream in blocks of 50 ms. The command goes through the
same check as for a recording: exactly one `-r`, no transmit option. The raw
data can optionally be captured to a file at the same time. That file can
later be evaluated with stages 1–4.

**Reading process.** A process of its own (`gnsslab/hackrfreader.py`) empties
the pipe and does nothing else. In a thread of the receiver it would share
Python's interpreter lock with tracking, navigation and position; the HackRF
tools hold only about 50 ms of samples, and what does not fit is lost without
a report. The process keeps up to 10 s in memory while the receiver is busy.
In the wideband mode the split process does the reading. This holds for every
band: a new band uses `HackRFSource` and never reads `hackrf_transfer` in the
receiver itself.

**Ring buffer.** It holds the last 3 s as complex samples with absolute
numbering. If the processing cannot keep up, the source drops blocks
instead of filling the memory. The gap is filled with zeros so that the time
axis stays correct. The display reports this as “dropped”.

**Tracking as a state machine.** The channel from stage 2 is now a
`ChannelTracker`. It processes as many code periods as there is data and then
waits. The loops keep their state. Only the last 36 s are stored, so the
memory does not grow even in hours of operation. The file evaluation
(`track_channel`) uses the same class and gives bit-identical results as
before.

**Satellite search in the background.** The search with 200 ms takes a few
seconds. It therefore runs in its own process, so the tracking does not stall.

* **First search:** 20 ms, with fewer than 4 detections 200 ms (like
  `staged_search`).
* **Afterwards:** every 30 s with 200 ms for all PRNs not tracked; as long as
  fewer than 4 channels run, already after 5 s.
* **Start values:** when a result arrives, its section is already seconds
  old. The code start is therefore advanced to the present by whole code
  periods: one period lasts 1 ms / (1 + f_D/f_L1). The Doppler changes by only
  a few Hz in this time, which the FLL catches.

**Navigation data.** Every 2 s the decoding of stage 3 runs per channel over
the stored window. Subframes found are collected by TOW count; error-free ones
replace disturbed ones. The time mark, i.e. which code period belongs to which
transmit time, is refreshed with every new HOW word.

**Position.** Every second a solution is computed with all channels that have
a time mark and an ephemeris. The epoch lies 0.25 s before the newest sample,
so that C/N0 and lock indicator are already computed there. The solution is
the same as in stage 4. The summary with plausibility check and Doppler check
covers the last 30 s.

## Ephemeris cache

Without prior knowledge the first position needs subframes 1, 2 and 3 of
every satellite. They come every 30 s and together take 18 s. Including lock
that is 25–40 s. Real receivers therefore store the orbit data.

GNSS-Lab stores every received ephemeris:

| System | Location |
|---|---|
| macOS | `~/Library/Application Support/GNSS-Lab/ephemerides.json` |
| Linux | `~/.local/share/gnsslab/ephemerides.json` |
| Windows | `%LOCALAPPDATA%\GNSS-Lab\ephemerides.json` |

Until 18 December 2026 the files were in the system's cache folder
(`~/Library/Caches/GNSS-Lab`, `~/.cache/gnsslab`). macOS empties it when the
disk runs full, and did so once (almanacs, ephemerides, OSNMA files gone).
The data folder above is not cleared; whatever is still in the old folder is
copied over on first use (`gnsslab.appdir`).

At the next start, ephemerides whose reference time t_oe is at most 2 h away
are used. Then the first position only needs the time mark from the next HOW
word, which comes every 6 s. As soon as a fresh ephemeris is received, it
replaces the stored one.

When replaying recordings the cache stays off. Synthetic signals have
invented orbits and must never get into a real reception.

The same file also keeps the **almanacs** (stage 7, step 6): GPS subframes
4/5, Galileo words 7–10 and the BeiDou midi and reduced almanacs. They are
valid for weeks and are used for the search prediction below.

## Search prediction

The search is the slowest part of the start, above all for BeiDou (about
20 s of computing for 80 ms and 40 PRNs). With almanacs the receiver knows
which satellites are above the horizon. Before each search it computes the
elevation of every PRN not tracked and leaves out those below −5°. The
observer is the last position fix; before the first fix it is the reference
locator (`--reference`) with the computer clock, or the file time. A PRN
without an almanac is still searched; a cached ephemeris of the last day
stands in for a missing almanac. Every fourth search of a system checks all
PRNs again, in case an almanac is wrong or a new satellite has been
launched. The status line names the skipped PRNs; `--no-predict` switches
the prediction off.

Replay of the real recording of 11 December 2026 (stage 7) with a filled
almanac cache: the re-searches at 200 ms skipped 6 of 29 GPS, 7 of 31–33
Galileo and 6 of 38 BeiDou PRNs. Computing time per search fell from
6.6 to 3.4 s (GPS), 27.5 to 14.3 s (Galileo) and 67.8 to 46.4 s (BeiDou).
BeiDou gains least: almanacs for only 17 of the 40 PRNs had been received,
and a PRN without an almanac is still searched. The satellites found were
the same with and without prediction.

## Results

**Real recording `gps_l1_60s.bin` replayed in real time** (4 MS/s, 6 channels):

* **Compute load:** 40 % of one core, nothing dropped. The satellite search
  runs additionally in its own process.
* **Search:** all 6 satellites after 4.7 s, PRN 18, 26, 28, 29, 31 and 32.
* **Time marks:** after 10.7 s from subframe 5.
* **Ephemerides:** after 32.7 s. PRN 29 stays too weak for a complete
  ephemeris.
* **First position:** after 32.8 s, then every second in locator JO31jf54.
  All plausibility checks pass. Clock drift and Doppler check agree to
  0.01 ppm.

**Synthetic signal** (5 satellites, 2 MS/s):

| | cold start | warm start with cache |
|---|---|---|
| first position | 22.8 s | 6.8 s |
| solutions in 26 s | 3 | 19 |
| position error | 1–5 m | 1–5 m |

## Command line

```bash
gnsslab live                                     # HackRF, LNA 32 dB, VGA 30 dB, antenna power on
gnsslab live --capture ~/gps_live.bin            # also save the raw data
gnsslab live --duration 300 --json live.json     # 5 minutes, save the solutions
gnsslab live --file ~/gps_l1_60s.bin             # replay a recording in real time
gnsslab live --file ~/gps_l1_60s.bin --speed 0   # as fast as possible
```

A status line appears every second:

```
  45.0 s | -34 dBFS | load 41 % | channels 18*(36) 26*(35) 28*(31) 29(33) 31*(36) 32*(35) | 51.227707° 6.792795° 118 m JO31jf54 PDOP 3.7 14:55:43 UTC
```

A `*` marks satellites used in the solution, the number in brackets is C/N0
in dB-Hz. Events such as new satellites, time marks, ephemerides or losses
appear as separate lines in between. Ctrl+C ends the run and prints a summary.

| Option | Meaning |
|---|---|
| `--lna`, `--vga`, `--amp`, `--no-antenna-power` | as for `gnsslab record` |
| `--interval` | interval between positions |
| `--mask` | elevation mask |
| `--no-iono`, `--no-tropo` | switch off atmosphere corrections |
| `--reference` | locator for the check |
| `--cache FILE` | other location for the cache |
| `--no-cache` | do not use the cache |
| `--status-every` | interval between status lines |

## User interface

Tab **6 · Live**:

* **Controls:** choose the source (HackRF, or replay in real time or as fast
  as possible), then start/stop. The HackRF gain comes from tab 1. Elevation
  mask, reference locator and atmosphere corrections come from tab 5.
* **Status line:** run time, level, compute load and dropped data.
* **Position:** shown large with locator, height and UTC time, plus the
  moving mean and the plausibility check.
* **Channel table:** state (settling, bit search, PLL, ephemeris, ready),
  C/N0, Doppler, lock, subframes, origin of the ephemeris, azimuth, elevation
  and residual.
* **Sky view:** blue used, grey without ephemeris, red rejected.
* **Position cloud:** the last 10 minutes relative to the moving mean.
* **Log:** the events.

## Tests

`tests/test_live.py` checks:

* **Ring buffer:** wrap-around, gaps, access to dropped data.
* **Command:** HackRF command without length limit, still receive only.
* **Cache:** saving, loading and the 2 h window.
* **Piecewise tracking:** block by block with a 2 s storage window gives the
  same values as in one piece.
* **End to end via the command line:** synthetic signal with 25 s.
  Cold start: first position after about 23 s, error below 10 m. Then warm
  start from the cache: first position below 9 s, at least 15 solutions,
  clock drift and Doppler check 0.5 ppm, all checks pass.
* **HackRF source:** a stand-in program writes a file to standard output.
  Samples, level from the status lines and the capture are checked.

The user interface test replays a recording in the live tab.

## Satellite losses and diagnosis

A channel is given up if it is weak for too long: C/N0 below 24 dB-Hz or lock
indicator below 0.3. In live operation the limit is 4 s, for files 2 s.

* **Counter:** weak 200 ms windows count up, good ones count down twice as
  fast. On pure noise the C/N0 estimate scatters around 24–26 dB-Hz, i.e.
  around the threshold. Previously a single “good” window reset the counter,
  and a channel without signal could run forever.
* **Loss message:** it states C/N0 shortly before the loss and before that, as
  well as the level, for example “PRN 16: lost after 210.4 s (C/N0 last 22,
  before 30 dB-Hz; level −29.5 dBFS)”.
* **Several losses:** if three or more satellites are lost within 15 s, a note
  about jamming or shadowing at the receiver follows. Satellites leave the
  view one after another, not at the same time.
* **Level:** if it changes by 3 dB or more, a message appears. More power with
  worse C/N0 points to a jammer.
* **Re-search:** after a loss GNSS-Lab searches again after only 1 s.
* **Stale position:** the display marks it as “Last position … s ago”. The GPS
  week is remembered, the time of day is shown correctly even without the
  week.

## Galileo and BeiDou

With `--system both` (GUI: selector next to the source) the live receiver
uses Galileo E1 as well – see
[stage 6B](stage6_galileo.md#live-operation-and-user-interface). With
`--system all` it adds BeiDou B1C – see
[stage 7](stage7_beidou.md#live-operation-and-user-interface-step-5).

## Limits

* Live operation has been tried with replayed recordings and with the
  connected HackRF; long runs at the real antenna are still being evaluated.
* The compute load rises with the number of channels: about 7 % of one core
  per channel at 4 MS/s. At 2 MS/s it halves, with slightly lower accuracy.
* The search prediction only removes satellites below the horizon. Without
  an almanac in the cache, the first start still searches all PRNs.
