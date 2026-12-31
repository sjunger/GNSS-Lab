# Stage 5 – Live operation

Up to stage 4 GNSS-Lab evaluates finished recordings. In live operation
search, tracking, navigation data and position run continuously while the
HackRF receives. A new position comes every second.

## Structure

```
HackRF (libhackrf)    ──►  reader process  ──►  queue  ──►  ring buffer (3 s)
                                                                │
                   satellite search (own process) ◄─────────────┤
                                                                ▼
                                     channels: tracking block by block (50 ms each)
                                                                │
                                     navigation data every 2 s per channel
                                                                │
                                     position every second ─► display
```

**Data path.** The reader process receives through the library libhackrf
(`gnsslab/hackrflib.py`) and passes the stream on in blocks of 50 ms. Only a fixed list of
receive functions of the library is ever looked up; none of them can transmit. It has to be
the libhackrf installed together with `hackrf_transfer`. Without it, or with
`GNSSLAB_HACKRF_TRANSFER=1` in the environment, `hackrf_transfer` writes to standard output
with `-r -` as before; that command goes through the same check as for a recording: exactly
one `-r`, no transmit option. The raw data can optionally be captured to a file at the same time. That file can
later be evaluated with stages 1–4.

**Why not hackrf_transfer.** It is a program of its own at normal priority. With every core
taken by other programs it gets none in time, and samples are lost before GNSS-Lab sees
them. The USB thread of the library runs in the reader process and gets the same precedence
as the tracking (next but one paragraph). Measured with a stand-in for the library
([stage 16](stage16_two_hackrfs.md#second-hackrf-in-its-own-process-24-december-2026)): nothing
lost beside 26 threads of other programs. With two real HackRFs at 4 MS/s nothing was lost
in ten minutes either ([live run](stage16_two_hackrfs.md#live-run-with-direct-reading-through-libhackrf-25-december-2026-1527)).
Level and spectrum are the same as with `hackrf_transfer`.

**Recordings and wideband mode.** `gnsslab record`, the recording in the user interface and
the split process of the wideband mode start the same reading as a program of its own that
behaves like `hackrf_transfer -r -`: samples on standard output, the same status lines
(`hackrfreader.stream_command`). It keeps up to 10 s of samples in memory while nobody takes
them; beyond that it puts zeros in place of the samples and says so, so that the time axis
stays right. Without the library `hackrf_transfer` runs as before. Load test at 20 MS/s with a
stand-in for the library, 26 threads of other programs for 14 s, all cores busy: recording of
26 s complete, every byte right; wideband mode without a dropped or filled sample, at most
0.1 s behind. With a real HackRF at 20 MS/s: a recording of 600 s without a gap; losses in the
live wideband mode at first, none after two corrections, see [stage 7](stage7_beidou.md#wideband-mode-read-through-libhackrf-25-december-2026).

**All threads of the reading process.** libhackrf uses libusb, and libusb takes finished
transfers with a thread of its own, at normal priority. `priority.prefer_all()` therefore gives
every thread of the reading process precedence, not only our own.

**When the receiver does not keep up,** blocks wait: 2 s in the receiver, 10 s more in the
reading process. Until 25 December the receiver dropped everything beyond its 2 s, although the
reading process still had room.

**Reading process.** A process of its own (`gnsslab/hackrfreader.py`) reads
and does nothing else. In a thread of the receiver it would share
Python's interpreter lock with tracking, navigation and position; the HackRF
tools hold only about 50 ms of samples, and what does not fit is lost without
a report. The process keeps up to 10 s in memory while the receiver is busy.
In the wideband mode the split process does the reading. This holds for every
band: a new band uses `HackRFSource` and never reads the HackRF in the
receiver itself.

**Precedence over other programs (macOS).** The receiver needs only a part of one
core, but it needs it in time. When other programs keep all fast cores busy, tracking
falls behind and signal is lost (live on 23 December 2026: three times more than 25 s,
[stage 16](stage16_two_hackrfs.md)). With the HackRF the threads for reading, splitting
and tracking therefore use the time-constraint class of macOS, which is meant for audio
and measuring (`gnsslab/priority.py`); no special rights are needed. The helper threads
and, while receiving, the thread of the window get it as well: whoever holds Python's
interpreter lock and gets no core stops the tracking. Looking again after a data gap uses one
FFT thread for the same reason. The satellite search has low priority and takes longer
while the computer is busy ([more](#search-on-the-fast-cores-25-december-2026)).

**App Nap (macOS).** When the window is covered or another program is in front, macOS may
put the whole program with its child processes to the lowest priority, after about 30 s in
the tests. The time-constraint class is lost then, and tracking falls behind even on an
otherwise idle computer. The receiver therefore reports its reception as a
time-critical activity (`priority.Activity`) from start to stop. Two covered test windows side
by side: without the report the class was gone after 31 s, with it it stayed for the whole
minute. The computer may still go to sleep by itself when nobody uses it.

The window with two pretended HackRFs (recordings of 21 December) and other programs
computing for 25 s, half of them or more with the priority of a window:

| Threads of other programs | Precedence | Dropped by the receiver, per HackRF |
|---|---|---|
| 10 | class “user interactive” (first attempt) | 7.3 / 7.5 s |
| 10 | time constraint | 0 / 0 s |
| 10 | time constraint, helpers too | 0 / 0 s |
| 16 | time constraint | several seconds |
| 16 | time constraint, helpers too | 2.4 / 2.3 s |

The same with the window covered from the start and never in front:

| Threads of other programs | Precedence | Dropped by the receiver, per HackRF |
|---|---|---|
| 16 | without the report against App Nap | 52.2 / 52.2 s, beginning before the load |
| 16 | with it (as built) | 0 / 0 s |
| 10 | with it (as built) | 0 / 0 s |
| 2 | with it (as built) | 0 / 0 s |

With 16 threads much signal is still lost before the receiver (19.7 s in the covered run,
both HackRFs together) and the satellites are lost with it: `hackrf_transfer` is a program
of its own and keeps the normal priority. With 10 and 2 threads nothing was lost there. Live with two HackRFs and ten
threads: nothing dropped, 33 ms lost before the receiver. In a later live run beside a
virtual machine and emulators 18.6 s were lost all the same, and
11.6 s on each of two HackRFs in the run after it. The precedence held there; the window
and the tracking together had used up the one core that Python gives a process
([stage 16](stage16_two_hackrfs.md)). Not yet tried at 20 MS/s; on Linux and
Windows nothing changes.

**The window costs little.** Python runs the threads of a process on one core at a time, so
whatever the window needs is missing for the tracking. Twice per second a new state arrives;
until 24 December 2026 it filled both tables with new cells and drew every plot again. Now
only changed text is set, the sky view is drawn when a satellite has moved visibly, and
cloud and radar when there is a new position. With two HackRFs (recordings of 21 December,
4 + 7 channels, 90 to 120 s after the start):

| Share of one core | before | now |
|---|---|---|
| tables and plots of tab 6 | 0.20 | 0.02 |
| receiver | 0.50 | 0.48 |
| whole process | 0.76 | 0.55 |

Confirmed in a live run: 0.08 to 0.13 for the window instead of 0.28 to 0.33. Beside heavy
work of other programs signal is lost all the same, because the tracking itself then takes
longer. The second HackRF has therefore been given a process of its own
([stage 16](stage16_two_hackrfs.md)).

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
* **L5 and E5b band in real time:** the 20-ms search of every system first, the
  200-ms searches after them
  ([stage 14](stage14_e5b.md)). A satellite found by a long search is looked for
  again in the current signal with 40 ms, then with 200 ms.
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

### Search on the fast cores (25 December 2026)

On macOS the search process used to run in the background band, on the efficiency cores only,
so that it took no computing time from the tracking. Since the tracking has precedence
(`priority.py`) that is no longer needed, and it was expensive. Measured on a MacBook with M5
(4 fast, 6 efficiency cores), one run each:

| | background band | fast cores, low priority |
|---|---|---|
| BeiDou search, 6 PRNs, 80 ms, idle computer | 14.6 s | 2.4 s |
| the same under 14 load threads | not done after 42 s | 13.2 s |
| replay in real time (L1, 4 MS/s), first GPS search done after | 25.6 s | 5.2 s |

What applies now:

- The search runs on the fast cores, at first with low priority (`nice 10`); since 26 December
  at the priority of a window with one computing thread, see below.
- If the receiver is more than 1 s behind real time or signal was dropped, the search – a
  running one too – goes to the efficiency cores for 60 s, with a message.
  On macOS a second message says how many cores other programs use at that moment, at most once
  a minute (31 December 2026; tested without a HackRF, not yet seen live).
- The search process starts before the HackRF does. Under 14 load threads its start alone had
  taken about 20 s; the first search in a replay was done after 12.8 s instead of 32.3 s.
- Satellites found but refused because of the compute load (limit 80 %) used to be thrown away.
  They are kept for 180 s; when there is room, the strongest is looked at again in the
  current signal (200 ms) and taken, one every 10 s.

**Priority under full load (26 December 2026).** With `nice 10` a search under 26 load threads got next
to no computing time (live: 211 and 219 s). The same BeiDou search (6 PRNs, 80 ms) under
this load:

| Priority | FFT threads | done after |
|---|---|---|
| `nice 10` (as before) | 2 | not after 30 s |
| normal; class "user interactive" | 2 | not after 30 s |
| window (46) | 2 | 24.5 s |
| window (46), for all threads of the process | 2 | 24–25 s |
| **window (46)** | **1** | **10.8 and 12.8 s** |
| time constraint, as the tracking (97) | 1 | 12.2 s |

Helper threads of the Fourier transform hold up the search when they get no core. So it now runs with one
thread at the priority of a window, behind the tracking and the reading of the HackRF. On an
idle computer that costs about one second (4.2 instead of 3.2 s). In a wideband replay under this load nothing was
lost, and the tracking load stayed the same. Not on macOS: `nice 10` as before.

Long searches remain long: if 40 ms show too few Galileo satellites, the 200-ms stage takes
about 45 s more (4 MS/s, all 36 PRNs, fast cores).

In the replays nothing was dropped; the largest backlog was 0.55 s. With a
HackRF in the wideband mode the searches were as fast, but samples were lost
([stage 7](stage7_beidou.md)): under full load for lack of reserve in the split. With the cheaper
split nothing was lost in the repeated run, and there was no overrun. With `nice 10` a search
under full load took minutes; with the priority of a window and the cheaper tracking one of 7 PRNs with
200 ms took 82.6 s in the live run. Not yet checked with two HackRFs or on the
L5 band.

**Less computing per search (27 December 2026).** Two changes, with the same detections:

- *Correlation.* A few blocks at a time in a buffer that stays in the cache, and the phase
  ramp of the code Doppler carried on from block to block. The values agree with the previous ones to
  1e-6; one thread needs 25 to 31 % less time per Doppler step.
- *Doppler range.* Once the receiver offset is measured, satellites without an orbit were
  searched within ±6000 Hz of it. From the ground GPS reaches 4430 Hz on L1, Galileo 3450 Hz and
  BeiDou 3760 Hz. Now ±4800, ±3800 and ±4100 Hz are searched (scaled with the carrier on the
  other bands), which leaves about 340 Hz for a moving antenna. E14 and E18 fly on
  elongated orbits, reach up to 7150 Hz and keep ±6000 Hz.

BeiDou, 7 PRNs, 200 ms, offset known, in the search process of the receiver (one measurement each,
other programs were running on the computer):

| | before | now |
|---|---|---|
| no added load | 28.5 s | 15.8 s |
| 26 load processes | 38.5 s | 19.2 s |

The load here is not that of the live run (no tracking alongside), so the 82.6 s cannot be
compared directly. Not yet seen in a live run.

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

**Where to look in frequency** (since 23 December 2026). The orbits also give the
Doppler of each satellite; only the receiver's own offset is missing. It comes from
the clock drift of the position, or from the tracked satellites: measured minus
expected Doppler, as soon as at least two (and more than half) agree within 150 Hz.
That works right after the first detections and for a second HackRF, which has no
position of its own. The search then covers ±500 Hz around the expected value instead
of ±10 kHz; satellites without an orbit are searched ±6 kHz around the offset. Every
fourth search (L5 band: every twelfth) looks at the whole range of all PRNs again.
GLONASS keeps the wide search, because two satellites share a channel.

Checked with the L1 recording of 21 December 2026 (HackRF, 10 minutes): in eight
places the narrow 200-ms search found the same Galileo and GPS satellites as the wide
one, in a third of the time or less (Galileo 13–15 s → 4–5 s, GPS 2.3 s → 0.7 s). The
measured Doppler lay within 90 Hz of the expected one. Replayed in real time, the first
Galileo search took 1.1 s and had two satellites after 4.8 s; in the live run that
recorded it, the wide one took 67 s (live, a search runs slower than in a replay, so the
two times are not a direct comparison).

Live with two HackRFs (23 December 2026, 15:35; compared with the run an hour earlier
without the narrow search): repeated Galileo searches of the second HackRF 8–20 s instead
of 56–59 s, the full ones 52–57 s instead of 98 s, GPS 1–3 s instead of 8–10 s, L2C
2–10 s instead of 7–27 s (once 16 s, while other programs loaded the computer; its one
full search took 58 s).

**After the loss of all satellites** (long data gap, covered antenna) the receiver keeps
its measured offset for ten minutes. For two minutes it then looks every 2 s, GPS first,
only for satellites whose Doppler is known; a wide search would hold up the others (live:
57 s). Then the normal searches go on. Replay of the recording of 21 December with 25 s of
noise in its place: the four GPS satellites were back 2 s after the noise ended, with
time marks 4 s later. Live on 23 December 2026 after a gap: back after 3 s
([stage 16](stage16_two_hackrfs.md)).

## Results

**Real recording `gps_l1_60s.bin` replayed in real time** (4 MS/s, 6 channels):

* **Compute load:** 40 % of one core, nothing dropped. The satellite search
  runs additionally in its own process.
* **Search:** all 6 satellites after 4.7 s, PRN 18, 26, 28, 29, 31 and 32.
* **Time marks:** after 10.7 s from subframe 5.
* **Ephemerides:** after 32.7 s. PRN 29 stays too weak for a complete
  ephemeris.
* **First position:** after 32.8 s, then every second in locator JO31jf.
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

(The position is replaced by the centre of the locator square.)

```
  45.0 s | -34 dBFS | load 41 % | channels 18*(36) 26*(35) 28*(31) 29(33) 31*(36) 32*(35) | 51.2292° 6.7917° 118 m JO31jf PDOP 3.7 14:55:43 UTC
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

**Tabs 2–5 during a live run.** With the first live run each step tab gets a
switch *Recording | Live*. The live page shows this step of the running
receiver (or of a replay), updated twice a second:

* **2 · Satellite search:** newest search result of every satellite (tracked,
  found, not found, below the horizon, lost) with significance, C/N0 and
  Doppler, and a list of the last searches with their duration.
* **3 · Tracking:** C/N0, Doppler and lock of all channels over the last 36 s;
  for the satellite chosen in the table the prompt values, early/prompt/late
  and the discriminators of the last 3 s.
* **4 · Navigation:** the messages decoded in the last minute per satellite,
  their errors, satellite time, and the ephemeris and newest messages of the
  chosen satellite.
* **5 · Position:** text, sky view, cloud and radar as in tab 6, plus the
  course over 10 min: east/north/up, residuals, satellites used and PDOP.

The last state stays after the run. The recording page keeps the results of
the file and comes back when a step is run for a recording. The receiver
collects the details (`gnsslab/livedetail.py`) only for the tab on the screen,
and tab 6 is drawn only while it is in front: drawing shares the computing
time with the tracking. The command line collects nothing.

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
