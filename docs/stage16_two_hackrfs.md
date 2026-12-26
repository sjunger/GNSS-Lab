# Stage 16: two HackRFs, one position

Each HackRF receives one band. With two of them, two bands are received at the
same time – for example GPS L2C with the multi-band antenna on one and GPS L1 and
Galileo E1 with the old window antenna on the other – and all their satellites go
into one position.

Receive only, as everywhere in GNSS-Lab: each device is picked by its serial number and
read in a process of its own ([stage 5](stage5_live.md#structure)).

## The problem: two clocks

Every HackRF has its own crystal. Without a cable between them:

- the sample clocks run at slightly different rates (the two devices here differ
  by 0.16 ppm, about 49 m of range per second),
- the two streams start at slightly different moments (two processes, two USB
  transfers).

A plain least-squares solution would need one receiver clock per device, that is
one unknown more than with one HackRF: at least **5 satellites, at least one on
each device**.

## The tie

Both streams see the same GPS time, so the second stream can be tied to the first
by the signals alone – no clock cable, no trigger:

    t_B = t_A + Δ(t_A),     Δ(t) = Δ0 + δ · t

Δ0 is the start offset, δ = ε_B − ε_A the difference of the two crystal errors.
At every epoch the pseudoranges of both devices go into one solution with the
extra unknown "clock of B against A" (`position._least_squares(..., device=…)`).
If Δ is right, that clock is zero; otherwise it is −c·(Δ − Δ_true), and Δ improves
by b_B / c (three iterations). A straight line through the epoch values gives Δ0
and δ (`twodev.fit`, robust against single bad epochs).

Once tied, the channels of B are expressed in the frame of A (`twodev.to_frame`):

- code periods get the sample numbers of A,
- carrier frequency and phase get the clock of A (+ δ · f),
- what remains is the synthesizer error of each device: the estimator now keeps
  one per HackRF (`Estimator.lo_of`).

From there every later stage treats the satellites of B like those of A: Kalman
filter, carrier smoothing, Doppler velocity, the guard. The hardware delay of the
second band (filters, cable) ends up in Δ0 – the satellites of B then fit those of
A, which is all the position needs.

Live, the tie is kept over the last 300 s (`twodev.LiveTie`). It is used once it
rests on 5 epochs and its spread is below 30 m. A data gap of one stream shifts its
sample count and with it Δ: when the newest three values all leave the line by
more than 30 m, the tie starts afresh from them. Until the tie is ready the first
HackRF computes alone, as before.

## Two processes

In real time the receiver of the second HackRF runs in a process of its own
(`gnsslab/secondprocess.py`), because Python gives the threads of one process only one core
at a time. It is the ordinary receiver: it searches, tracks and decodes with its own reading
and search processes. The first process keeps the first HackRF, the joint position, the guard
and the window. In place of the second receiver it holds a stand-in that

- asks for the measurements up to the sample of the next epoch and gets the last 10 s of
  every ready satellite, about once per second,
- receives messages, the state of the channels and the details for tabs 2 to 4,
- learns of missing samples, so that the time tie is confirmed again before it is used.

Both streams start only when the second process is ready. If it ends unexpectedly, the first
receiver reports it and goes on alone; if the first one ends, the second one stops. A
replay as fast as possible stays in one process, where both recordings advance in step.

## In the user interface

Tab *Live*, third row: **Second HackRF** switches it on. Next to it: the band and
systems of the second HackRF, its serial number (or the last digits, as
`hackrf_info` shows them; the first HackRF is then the other connected one),
for a replay the recording of the second HackRF, **Common clock (sync)** and
**Ionosphere-free**. The satellites of the second HackRF appear in the table with
"(B)", its messages in the log with "B:", and the status line shows the tie
("tying" / "tied": offset and crystal difference, restarts). The guard table holds
the check "Same satellite, two bands". With two HackRFs the clock drift is not
stored by the user interface (it belongs to one device; the command line stores
it per serial number).

Replay of the captured 16:18 run in the user interface (150 s, as fast as possible):
tie −0.234 ppm, 4 L2C satellites of A and 8 of B, the two-band check "range within
5 m, range rate within 0.6 m/s", Doppler check 0 Hz spread. Not yet run with the
two HackRFs from the user interface.

## Synchronised HackRFs (`--sync`)

Two modes, chosen by one option: **free-running** (default, no cable, crystal
difference estimated from the signals) and **synchronised** (`--sync`, common clock).
Both for recordings (`gnsslab pos A --second B --sync`) and live
(`gnsslab live … --second-system … --sync`).


With CLKOUT of one HackRF on CLKIN of the other both run on the same crystal. Then
δ = 0 by construction and only the constant Δ0 is estimated. If the epoch values do
not stay constant, the tie says so ("probably not synchronised") and is not used.

Note: a HackRF with a PortaPack and a built-in TCXO may already drive CLKIN from
that TCXO. Check this before connecting a clock cable. GNSS-Lab never needs the
cable: without `--sync` the tie estimates the crystal difference itself.

## Clock drift per device

The stored receiver clock drift (`drift.json`, start value of the frequency
offset for searches) is now kept per serial number. After a live run with two
HackRFs each gets its own value: A from the position, B from A plus δ. Runs
without a serial number keep using the top-level value as before.

## Commands

From two recordings made at the same time:

    gnsslab pos a_l2.bin --system l2c --fc 1227.6e6 \
        --second b_l1.bin --second-system gps

Live (serial numbers or their last digits, as `hackrf_info` shows them):

    gnsslab live --system l2c --lna 24 --serial 2e517453 \
        --second-system both --second-serial 2f566163

Replay of two recordings: `gnsslab live --file a.bin --second-file b.bin
--second-system …`. Further options: `--second-lna`, `--second-vga`,
`--second-no-antenna-power`, `--second-fs`, `--second-offset` (file mode, start
of B minus start of A), `--sync`.

## Checked so far

**Step 1, hardware (21 December 2026).** Both HackRFs (PortaPack, TCXO, firmware
2.4.0) on their own USB buses, 60 s at the same time with 4 MS/s each: no overrun,
no gap (`gnsslab gaps` on both; the weak L1 file of B checked again on 25 December
with long probes). Crystal errors +0.348 ppm (A) and about +0.19 ppm
(B).

**Recordings (same 60 s).** A: GPS L2C, 6 satellites. B: GPS L1 with the old
antenna, 4 satellites, 2 of them with a complete ephemeris – not enough for a
position of its own. Together:

| | satellites | PDOP | horizontal error (median) |
|---|---|---|---|
| A alone (L2C) | 6 | 3.4 | 14.3 m |
| A + B (L2C + L1) | 8 | 2.8 | 1.2 m |

The error is measured against the position of the L5 band (live run of 20 December
2026), which is itself not surveyed. Tie: start offset below 1 µs (both recordings
started within a microsecond), crystal difference −0.162 ppm, spread 5 m over 59
epochs. After the tie, the Dopplers of both devices agree to 1 Hz.

**Replay of both recordings through the live path**: tie ready after 5 epochs
(−0.164 ppm), then 9 satellites in the position (3 of B).

**Synthetic tests** (`tests/test_twodev.py`): free-running crystals 0.8 ppm apart
with a start offset of 3.2 ms and different sample rates (4 and 20 MS/s), common
clock, `--sync` with clocks that differ (detected), too few satellites, the carrier
correction and the drift per serial number.

**Live with both HackRFs (21 December 2026, 15:33, 10 min).** A: SPK6618H on L2C
(LNA 24), B: old window antenna on GPS L1 and Galileo E1 (LNA 24 as well, by
default the value of `--lna`). Both streams without a gap, compute load 23 % of one
core for both receivers together.

- Tie ready after a few epochs; at the end start offset −0.048 ms, crystal
  difference −0.223 ppm (the recording 90 min earlier: −0.162 ppm – the second
  HackRF had just been plugged in, its TCXO was still settling), spread 11.6 m over
  146 epochs. Twice three epochs in a row left the line by more than 30 m (a weak
  satellite of B, PRN 26 at 27 dB-Hz, lost and found several times) and the tie
  started afresh; it was ready again 2 s later each time.
- First position after 66 s, 534 positions, 526 of them with satellites of B:
  usually 4 L2C (A) and 5–7 of B (GPS and Galileo), PDOP 3.1–3.4 instead of about 7
  with A alone.
- Error against the L5 band: 9.8 m horizontally (median, 95 % below 27 m); in the
  first 450 s 5–8 m, in the last 90 s 17–23 m with up to 19 m in height, while
  satellites of B faded (E03 down to 16 dB-Hz, PRN 18 lost) and only three L2C
  satellites were left on A. The residuals rose to 12 m (RMS).

**What went wrong in that run, and the fixes.** The residuals of the GPS L1
satellites of B drifted away together, to −11 m at the end, while the same
satellite on L2C (G28) stayed at +2 m. Weak signals were not the cause (they are
weighted by C/N0 anyway). Two faults of the tie:

1. *The tracking data of B were not copied.* The first receiver uses B's channels
   at its own next epoch; by then B's tracker had moved its data, and the time of
   B's satellites was off by exactly 10 s in some epochs (found in a replay).
   Now B hands over a copy.
2. *The line over 300 s lagged.* The crystal of B was still warming up: −0.162 ppm
   against A at 15:03, −0.223 ppm at 15:43, −0.242 ppm at 16:28. The tie now uses
   60 s (`twodev.WINDOW_S`); for recordings Δ is smoothed locally (`twodev.smooth`)
   and the carrier gets the crystal difference of the moment.

In addition, what the tie leaves is estimated in every epoch as one more unknown
(`Solution.dev_m`, with at least two satellites of B) and taken off the
measurements of B as a running mean over 30 epochs (jumps of more than 100 m are
not taken).

**Second live run with raw data capture (21 December 2026, 16:18, 10 min,
`--capture`, `--second-capture`).** Same set-up. No gap, compute load 26 %, tie
ready after 56 s and never restarted (spread 2.3 m, crystal difference −0.242 ppm,
remaining offset −1.3 m). The residuals are now alike on both devices: RMS 5.7 m
(A), 5.9 m (B GPS), 6.4 m (B Galileo). The guard reported "Doppler/orbit" once for
10 s and named the satellite: G18 L2C +132 Hz, the other 7 within ±31 Hz.

The captured 600 s, computed again from the files:

| | satellites | PDOP | horizontal (median / 95 %) | height (median) |
|---|---|---|---|---|
| A alone (L2C) | 4 | 21 | 8.4 m / 30 m | −18 m |
| A + B GPS L1 | 7 | 3.5 | 7.2 m / 20 m | +3 m |
| A + B GPS L1 + Galileo E1 | 10 | 2.7 | 9.3 m / 15 m | +3 m |

The second HackRF makes the position usable at all (PDOP 21 → 2.7) and much
steadier (95 % 30 m → 15 m, height −18 m → +3 m). The median of about 8 m stays in
every variant, also in the L2C run of the morning with 7 satellites (8.5 m): it is
common to all signals, so it lies in the reference (the position of the L5 band,
not surveyed) or in the window site, not in the tie. The receiver bias GPS–Galileo
came out at +10 m (33 ns) with the second HackRF – Galileo is received by B only.

## Limits

- Two different bands only: a satellite id received by both devices (same band
  on both) is used from the first one only.
- After a gap the second HackRF waits for its own time marks (the time sharing of
  the L5, E5b and L2 bands works within one device).
- Not yet in the user interface (command line only).
- No ionosphere-free combination yet, and no cross-band guard check (L1 against
  L2C/L5 of the same satellite) – the obvious next steps with two bands.

## Ionosphere-free combination (`--iono-free`)

A GPS satellite received on L1 by one HackRF and on L2C (or L5) by the other gives
its ionospheric delay away: the delay is (f_L1/f)² times larger on the lower band.
With `--iono-free` (for `gnsslab pos` and `gnsslab live`) each such satellite
becomes one measurement

    P_IF = (γ·P1 − P2) / (γ − 1),   γ = (f_L1 / f2)²   (2.55 for L2, 1.79 for L5)

formed on the satellite times after each band's own clock correction (T_GD, ISC),
with the orbit of the L1 message and no ionosphere model (`gnsslab/ionofree.py`,
satellite id `G28 IF`). The two single-band rows of that satellite are left out;
satellites seen on one band only stay as they are. The receiver clock of the
combined rows differs from that of the single-band rows by the hardware delays of
both bands – one more unknown ("bias of these rows"). The price is noise: about
3× that of one signal for L1/L2C (2.6× for L1/L5), and the same for multipath;
the filter weights the rows accordingly. Only GPS for now; Galileo E1/E5 and
BeiDou B1C/B2a would work the same way.

**Result on the captured run (21 December 2026, 600 s, window site):**

| | satellites | PDOP | horizontal (median / 95 %) |
|---|---|---|---|
| A + B GPS, single bands | 7 | 3.5 | 7.2 m / 20 m |
| A + B GPS, 3 satellites ionosphere-free | 5 | 4.0 | 30 m / 102 m |
| A + B GPS + Galileo, single bands | 10 | 2.7 | 9.3 m / 15 m |
| A + B GPS + Galileo, ionosphere-free | 8 | 3.0 | 36 m / 53 m |

Worse, and for a plain reason: what the ionosphere model left on L1 was only
−1 to +6 m (from the L2C − L1 residuals of the three satellites on both bands),
while the code noise and multipath of each band at the window scatter by 3–6 m –
tripled by the combination. Two satellites fewer and one unknown more add to it.
So the option stays off by default. It pays off where the ionosphere is large
against the noise: at noon and in high solar activity, in a magnetic storm, at an
antenna with a clear view, or later with carrier phases.

## Guard: the same satellite on two bands (`band_pair`)

With two HackRFs on two bands, a satellite is often received twice, e.g. GPS on L1 by
one device and on L2C (or L5) by the other. Both signals come from the same
satellite over the same path, so they must agree – up to the ionosphere, which
differs between the bands by a few metres. A spoofer that sends only L1 (the
usual case: cheap spoofers and most attacks known so far stay on L1) would have
to match the genuine L2C signal satellite by satellite. The guard compares, in
every live epoch:

* **range:** the residual of the L1 measurement minus that of the L2C measurement
  in the joint single-epoch solution (the tie and the remaining offset of the
  second HackRF are common to all satellites of that device and drop out);
* **range rate:** each carrier divided by its own frequency, as speed. After the
  tie both carriers carry the same crystal error; what the tie leaves is taken
  off as the median of the pairs (with at least three). Carriers that wander by
  more than 20 Hz within a second (slipped loop) are left out.

The check reports "suspicious" from 40 m or 8 m/s and "alarm" from 100 m or
20 m/s, each only after three epochs in a row, and names the satellite, e.g.
"G28 L1 against G28 L2C: range +231 m – one band does not fit the other; 3 of the
other 4 too".

**Normal values (captured run, 21 December 2026, 600 s, G26, G28 and G31 on both
bands):**

| | spread (σ) | largest value |
|---|---|---|
| range L1 − L2C | 3.7–4.4 m | 17 m |
| range rate L1 − L2C | 0.1 m/s (G26 rising: 0.9 m/s) | 4.9 m/s (G26) |

**All stored runs with L1 and L2C (evaluated 26 December 2026):** 21 result files of 21 to
26 December, 29 800 comparisons of one satellite on both bands (some runs are contained twice,
live and replayed). 95 % are within 14 m, the largest is 53 m, 2 single epochs exceed the
40 m for "suspicious". As three epochs in a row are needed, that is no false alarm of the range in
these runs.

**Galileo and BeiDou (since 26 December 2026):** the check also takes Galileo E1 with E5a or E5b and
BeiDou B1C (else B1I) with B2a, B2b or B3I, GLONASS G1 with G2, so a spoofer of the L1 band has to match the lower band
of three systems. The range rate needed a change for it: the tracking values come every 4 ms on E1 and
every 10 ms on B1C, not every ms. Checked with synthetic channels only: all stored runs with two HackRFs used
L2C, where neither system has a signal. A run with L1 and L5/E5a/B2a is still to come; constant
differences between the bands of a few metres (hardware) are expected and within the limits.

**Synthetic L1 spoofer** (a place next to the true one, L2C genuine, five
satellites on both bands): 100 m away → suspicious (77 m), 300 m → alarm (231 m),
1 km → alarm (419 m).

**Limits:**

* A spoofer that shifts only the *time* of L1 for all satellites alike is taken
  up by the tie between the devices – unless the HackRFs share a clock (`--sync`),
  where the tie would then no longer fit and says so.
* A spoofer that sends all bands consistently (L1 and L2 and L5) is not seen by
  this check; the other checks still apply.
* The range rate sees a spoofer only if its Dopplers differ from the true ones:
  a faked place a few kilometres away changes them by well under 1 m/s, a faked
  motion or a replay (meaconing) with delay drift by more.
* The spoofer is only synthetic (signals for tests exist only as files and are
  never transmitted).

**First live run (21 December 2026, 18:01, 10 min):** a thin sky in the evening –
only G26, G27 and G31 on both bands, plus E30 and E34 on B; PDOP 10–11, 20 epochs
dropped for weak geometry (6–7 satellites against 6 unknowns). No finding of the
check – but the live log only shows changes, so it could not tell whether the
check ran at all. Since then a live run ends with a list of all checks and how
often each was evaluated (also in `--json`). Replaying the 16:18 capture through
the live path then showed the check evaluated 62 times – but with the range only:
live, only about 0.25 s of tracking lie beyond an epoch, and the range rate needs
±0.5 s. Both bands are now compared at the same moment 0.55 s before the end of
the data (replay of 300 s: 244 evaluations, range within 3 m, range rate within
0.6 m/s). Seen live on 22 December 2026, see the end of this page.

## Doppler finding when the tie forms

Three times on 21 December 2026 the guard reported "Doppler/orbit suspicious" for
10–20 s, each time just when the satellites of the second HackRF first entered the
joint position: live at 57 s (G18 L2C +132 Hz) and at 106 s (G27 L2C +114 Hz), and
once in a replay (G16 L1 +112 Hz). The carriers themselves were fine (all L2C
satellites of the capture at −413 Hz, the crystal error, within 3 Hz).

The cause: when the tie has just formed (five epochs), its crystal difference can
still be off by some hundredths of a ppm, so B's carriers are off as a group by
tens of hertz. The velocity solution had one clock drift for all satellites and
put that into the receiver velocity (7.9 m/s for a fixed antenna in the 18:01
run). The Doppler check then predicted every satellite with that velocity; at the
window nearly all satellites stand in one direction, so the one in another
direction stood out. Now the velocity solution gives the second HackRF's
satellites a drift of their own (with at least two of them and two others; else
it leaves them out), and the Doppler check takes the crystal per device. Replay of
300 s afterwards: no finding, velocity 0.1–1.3 m/s at the start, 0.2 m/s on average.
Live on 22 December 2026: see below.

## Live run 22 December 2026

12:01, 600 s, A on L2C (multi-band antenna), B on L1/E1 (old L1 antenna), nothing
dropped, compute load 23 % of one core. First position after 45.8 s, tie at 51.0 s
(5 epochs, spread 1.5 m, crystal difference −0.242 ppm; at the end −0.257 ppm,
spread 3.9 m, remaining offset −3.3 m). 10–13 satellites once Galileo had joined
(58 s; 6–7 before), PDOP 2.2–2.4, up to 4.9 towards the end after G15 was lost on both bands.

* **Same satellite, two bands:** 549 evaluations, no finding. G10, G13, G25 and G32
  on both bands, mostly two at a time. Range L1 − L2C from the saved residuals:
  mean −1.8 to +0.8 m, spread (σ) 6.8–7.8 m, largest value 29 m (limit 40 m). The
  range rate was compared (1.6 m/s in the last evaluation, limit 8 m/s); its course
  over the run is not saved.
* **Drift of the second HackRF:** no Doppler/orbit finding, neither after the tie nor
  later (111 evaluations, one every five solutions). Speed of the fixed antenna
  0.4–1.0 m/s in the 25 s around the tie and 0.34 m/s on average; the largest value,
  1.2 m/s, was before the tie.
* **Summary at the end of the run:** printed, and in `--json`; all evaluated checks
  normal.

This is one run without a finding, not a proof that the tie can never cause one. That
the check reports a spoofer is still shown with synthetic signals only.

**Epochs solved twice – found and fixed the same day.** 90 of the 554 solutions had
the same epoch as the one before, and 90 seconds had none (464 different epochs; the
evaluation counts above include the repeats). The second HackRF stored its channels
once per second. When the position was due just before that moment, it took the list of
the second before again, and left out a second at the next one. Now:

* the channels of both devices are collected at the moment of the position;
* the position waits for the signal of the second HackRF, up to 3 s. If that stops,
  the first one goes on alone;
* the epoch of the tie lies in the signal of both. Before, a second stream arriving
  more than 0.25 s late could stay untied (found in the replay).

Checked with a replay of the recording of 21 December in real time (130 s), the second
stream delayed by 0, 0.5 and 0.98 s: tied each time, no epoch twice, none left out
(delayed: steps of 0.7–1.35 s). Confirmed live the same day, see below.

## Second live run 22 December 2026 (after the fix)

13:59, 600 s, same bands and antennas as at noon. Nothing dropped, compute load 21 %
of one core, tie at 60.0 s (5 epochs, spread 0.7 m), first position after 60.8 s.

* **Epochs:** 539 solutions, 539 different epochs, none left out; steps 0.75–1.25 s.
* **Position:** 6–11 satellites, PDOP 2.6 (median). Horizontal error against the mean
  of long earlier runs 8.7 m (median), 95 % below 26 m, largest 28 m.
* **Guard:** normal, no finding; the same satellites on two bands agreed throughout.

**The height wandered – cause found and fixed the same day.** Between about 160 and
200 s it fell from about 100 m to 43 m and came back within half a minute; the filter
rejected G29 on both bands although it was the strongest satellite.

The line of the tie (Δ0 + δ·t) is fitted anew every second. The carrier phase of the
second HackRF was converted with δ·t alone. Slope and start offset change against each
other: a slope 0.01 m/s different leaves Δ of the moment, and so the code, as it was,
but moved the carrier by 0.6 m after one minute and 6 m after ten. The carrier
smoothing followed, ran away from the code, and started afresh at 20 m – for every
satellite of the second HackRF at another time. The carrier now follows the whole Δ.
Recordings were not affected (their tie is fixed), nor was a single HackRF.

Replay of the ten minutes of 21 December, against the live run that recorded them (the
epoch fix above is included as well):

| | live run, before | replay, now |
|---|---|---|
| jumps of a residual > 10 m | 68 | 1 |
| measurements rejected | 56 | 1 |
| horizontal error, median | 13.1 m | 5.3 m |
| horizontal error, 95 % | 22.6 m | 31.9 m |
| height error, median | 7.7 m | 9.4 m |

The larger errors come from 340–420 s, where G18 on L2C is 10–17 m off. The first
HackRF alone shows a disturbance at the same time (height up to 73 m off), so it is in
the recorded signal, not in the tie. Confirmed live the same
day, see below.

## Third live run 22 December 2026 (after both fixes)

16:49, 600 s, same bands and antennas. Nothing dropped, compute load 22 % of one core,
first position after 51.8 s, tie at 56.0 s. The three runs of the day:

| | 12:01 | 13:59 | 16:49 |
|---|---|---|---|
| epoch fix / carrier fix | no / no | yes / no | yes / yes |
| solutions, of them repeated | 554, 90 | 539, 0 | 548, 0 |
| satellites, PDOP (median) | 12, 2.4 | 11, 2.6 | 10, 2.7 |
| height against the reference | −26 to +18 m | −55 to +22 m | **−6 to +6 m** |
| spread of the height (σ) | 10.2 m | 13.3 m | **2.6 m** |
| horizontal error, median / 95 % | 6.2 / 16.6 m | 8.7 / 25.9 m | 8.2 / 15.9 m |
| jumps of a residual > 10 m | 148 | 116 | 12 |
| measurements rejected | 8 | 237 | 8 |

The satellites differ from run to run, so the horizontal errors compare only roughly.
G04 on L2C (24–28 dB-Hz) and G16 (28–32 dB-Hz) were lost once each. Guard: normal, no
finding. The second stream did not stop and there was no data gap, so waiting for a late
stream and going on alone are checked by test only (a constant delay also by replay).

## User interface with two real HackRFs (22 December 2026)

17:47, 600 s, the real window with a script at the controls; L2C and L1/E1 as before.

* **Operation:** Start took the right device for each band. Stop ended the run after
  0.4 s, a second start worked, and closing the window while receiving took 0.2 s; no
  process was left.
* **Reception:** nothing dropped, compute load about 21 % of one core, also while the
  tabs were changed. The window answered within 0.25 s at all times.
* **Position:** first after 63.8 s, then every second until 547 s (483, none twice, none
  left out); horizontal error 11.2 m (median), 95 % below 30.4 m, PDOP 5.1. Then E25 was
  lost at 23 dB-Hz. G26, G27 and G31 on both bands and E10 are only four different
  satellites, too few with the GPS–Galileo bias (PDOP 192): no position, and the reason
  is reported.
* **Display:** tab 6 shows the satellites of both devices, the tie and the guard; tab 5
  position, sky and curves.

In this run tabs 2, 3 and 4 showed only the first HackRF. **Since then they show both:**
satellites of the second one follow in the tables and curves, marked (B), and can be chosen
like the others; tab 2 says what each device is searching. Checked with the recordings of
21 December replayed in the interface, then live (21:28, below).

A first run at 17:29 does not count for the display: the test script stopped the whole
program four times for about 8 s. It did show real gaps in both streams at once. The
satellites mostly came back at once, the tie held and the guard stayed normal. After
one gap the position was off for three seconds, by up to 245 m, with only four satellites
(PDOP 6.7); the cause is found and corrected, see below.

## After a data gap: position running away, wrong time (22 December 2026)

**The 245 m.** The first position after the gap was right; then it moved away at some
90 m/s for three seconds until the filter started anew. The filter starts from the
velocity of the first epoch. With four satellites nothing contradicts a wrong Doppler (a
carrier that slips just after re-acquisition), yet the velocity was taken as good to
1 m/s, and the correct Dopplers that followed were rejected as outliers. That fits the
course of the position; the Dopplers themselves were not recorded. The code is not the
cause: 61 re-acquisitions in the recording of 21 December were within 16 m after 1 s. Now

* the filter starts with a velocity only if a fifth satellite confirms it, otherwise with
  an open one,
* when most Dopplers contradict the velocity in two epochs in a row, the velocity is
  given up, not the Dopplers.

**Found on the way: 15 km off after a gap of unknown length** (samples lost before they
reach the program, not counted). After a gap L2C takes the time from the pilot code, which
repeats after 1.5 s; a gap of 6.5 s was taken for its rest of 0.5 s. Now the length is the
one that puts the codes of all satellites in line with the last position – they move on
differently in each 1.5 s. If that is not clear, the receiver waits for the messages.
Replay of the recordings with 6.5 s cut out of both: length found as 6500.00 ms, position
within 8 m horizontally (before: 15 km).

**Tie after such a gap.** It did not come back within the replay (up to a minute). The new
values were steady to a few metres from the first second, but they were fitted together
with the old ones into a line that fits neither, and that switched off the detection of
the jump. The tie jumps even if both streams lose the same length: the crystals drift apart
in the meantime (6.5 s at 0.24 ppm: 460 m). Now values off the line are kept apart, and
three in a row that agree with each other start the tie afresh.

The two devices may also notice the gap at different times. Until the second one did, its
old time marks went into the position (up to 500 m in height for five seconds). Now the
tie is not used after a gap of unknown length until an epoch confirms it or it has started
afresh. Two replays, both streams 6.5 s short and one of them 0.1 s more: joint position
again 4.3 and 5.0 s after the second HackRF had its time marks.

These corrections have not met a real gap yet.

## Live run in the interface after these changes (22 December 2026, 21:28)

600 s, L2C and L1/E1 as before, few satellites in view (GPS: G01 on both bands, G08 weak).

* **Tabs 2 to 4** showed the satellites of both devices from the first minute to the end;
  G01, received by both, is listed twice, once with (B).
* Nothing dropped, compute load about 14 % of one core, guard normal; Stop after 0.4 s,
  second start and closing while receiving as before.
* Tied after 120 s, first position after 120.8 s, then every second to the end (485, none
  twice, none left out). Horizontal error 6.2 m (median), 95 % below 13.8 m.
* The first six positions, five satellites with PDOP 29, were up to 142 m off
  horizontally and 195 m in height; right from the sixth satellite on. Such positions
  are now marked as uncertain ([stage 4](stage4_position.md#weak-geometry)).
* The height was up to some 65 m too low around 400 s, with PDOP 4.6 (see below).
* No data gap occurred: the corrections above remain tested by replay only.
* With three systems the labels under the bars of tab 2 overlapped; corrected afterwards.

**The height error around 400 s comes from the range of G08, not from the filter's
arithmetic or the tie** as far as the positions show (raw data were not recorded). The
direction of the error agrees with a wrong range of G08 on L2C alone (cosine 0.98 going
down, 0.99 coming back; next best 0.84): about 50 m too long for a minute. At 75° elevation G08
was the only satellite high in the sky, so the height hangs on it; at 27 dB-Hz it was weak.

The likely reason is a reflection. The recording of 21 December shows the same kind of
error in the raw signal, smaller: the code of G18 L2C (31 dB-Hz) swings by some 20 m
within 70 s while its carrier stays locked; the strong satellites move by 4 m.

No change to the smoothing: letting the carrier bridge such swings halves them in a
simulation with 4 m of code noise, but hardly helps with 8 m (weak satellites) and handles
real carrier slips worse. What helps is a second satellite high in the sky.

**Height against the exact position in the window.** It showed +57 to +74 m although the
height was right to some metres: the entered height was one above sea level, the program
expected it above the ellipsoid. It now converts by itself
([stage 4](stage4_position.md#heights)).

## Live run in the interface (23 December 2026, 9:40)

Ten minutes, L2C on the multi-band antenna and L1/E1 on the old one, both indoors at the
window, as before.

* Nothing dropped, no data gap, guard without a warning; Stop after 0.5 s, second start
  and closing while receiving as before.
* First position after 55.8 s, from the five L2C satellites alone; the second HackRF was
  tied 4 s later. 550 positions, one every second, none left out.
* The new height display works: above sea level and above the ellipsoid, and the deviation
  from the exact position without a conversion by hand.
* No position was marked as uncertain: PDOP was 8.5 at most in the medians over 30 s and
  never reached 15. The mark itself therefore has not been seen live yet.
* Horizontal error 13.6 m (median), 95 % below 40.7 m; height 2 m too high (median).
  All satellites stood between south-west and west-north-west (PDOP 6 to 7): 29 m
  (median). With G10 as sixth L2C satellite from 350 s on (PDOP 2.6): 11 m.
* The estimated error of the radar view was too small here: 19 % of the positions were
  nearer than the value, 86 % within 1.5 times and all within twice the value. The error
  was again nearly constant, which the residuals cannot show
  ([stage 4](stage4_position.md#estimated-error-of-the-radar-view)).

## Live run with the pulse limiting (23 December 2026, 14:27)

The same setup for ten minutes, the first run in which the satellite search and the
double-peak check scale down interference pulses
([stage 1](stage1_acquisition.md#interference-pulses)).

* Nothing dropped, no data gap, no guard warning; Stop after 0.5 s, second start and
  closing while receiving as before.
* No search reported a satellite that did not exist. E28, very weak (27 dB-Hz), was lost
  after 3.2 s the first time; found again 84 s later, it delivered its time mark. The earlier
  runs in the interface had no false detections either, so this run shows that nothing got
  worse, not a gain. No raw data was recorded, so whether there were pulses is not known.
* First position after 61.8 s, the second HackRF tied 4 s later; 545 positions, one every
  second. Up to eleven satellites, PDOP 4.7 to 4.9.
* Horizontal error 10.6 m (median), 95 % below 23.7 m; height 3.5 m too high (median, 90 %
  between −12 and +15 m).
* The estimated error of the radar view fitted this time: 82 % of the positions were nearer
  than the value, all but 1 % within 1.5 times.

## Live run with the narrow search and a real gap (23 December 2026, 15:35)

Ten minutes, the same setup, with the search near the expected Doppler
([stage 5](stage5_live.md#search-prediction)).

* First position after 52.8 s, up to twelve satellites (PDOP 2.9). In the undisturbed part
  the horizontal error was 3.9 m (median), 95 % below 24.4 m, the height 1.6 m too low
  (median) – with more satellites and better geometry than in the runs before.
* **From 183 to 222 s both receivers lost 25.8 s of signal**, in 132 pieces: other programs
  (several builds and three emulators, started on the same computer at that time) took the
  computing time. Without them the load was 30 % of a core.
* It was the first real gap with two HackRFs. The first HackRF had its four L2C satellites
  back within a second after each jump and gave a position again at 222 s. No position
  was given in between, from 194 s on.
* With only four satellites (PDOP 16) the first positions were 96 m off and came down to
  13 m within 13 s. **The mark "weak satellite geometry" appeared live for the first time**
  and stood there until the second HackRF helped again.
* The second HackRF lost all satellites. Its wide Galileo search took 57 s and held up the
  GPS search, so its satellites came back only at 280 to 284 s; the new tie stood at 297 s,
  2 µs beside the old one, and the position was normal again (nine satellites at 338 s).
  The measured offset of the crystal was forgotten when all satellites were lost. It is
  kept now, and the search after such a loss is quick
  ([stage 5](stage5_live.md#search-prediction)).

**Slope of the tie.** The crystal difference followed from the first five epoch values
only roughly: an error of 0.018 ppm, seen in a replay, is 5 m/s, and the tie left its own
limit of 30 m after some seconds. Until the values span 20 s the slope is now taken
from the Dopplers of the satellites that both HackRFs receive (L2C on one, L1 on the
other): the satellite's motion cancels, the crystals remain. In a replay it gave
−0.236 ppm against −0.233 ppm from the long line. Without a common satellite the slope of
a longer stretch before the gap is used, otherwise the fit as before. Right after a
return the epoch values themselves can still move by more than 30 m (few satellites, code
not yet smoothed); the tie then starts afresh once more, as in the replay after 10 s.

## Live run with the quick return (23 December 2026, 16:45)

Ten minutes, the same setup, with the kept offset, the quick searches and the slope of
the tie from the Dopplers. Again other programs (a virtual machine with up to five cores
and several emulators, recorded this time) took the computing time, from 287 to 326 s;
27.9 s of signal were lost.

| | 15:35, before | 16:45, now |
|---|---|---|
| Signal lost | 25.8 s in 183–222 s | 27.9 s in 287–326 s |
| GPS of the second HackRF found again after the end | 62 s | 3 s |
| Second HackRF back in the position | 70 s | 11 s |
| Tie | found afresh, 75 s after the end | kept, no new start |

* First position after 47.8 s. Before the gap the horizontal error was 4.9 m (median),
  95 % below 14.3 m, height 3.3 m too low, with up to twelve satellites; the tie did not
  start afresh once in the whole run.
* The first position after the gap, from four L2C satellites, was 55 m off; when the
  second HackRF joined it was 34 m, 10 s later 15 m.
* The guard reported a common drop of C/N0 for 18 s during the disturbance. Whether that
  was only the missing signal is not known: an antenna was to be covered at that time.

The receiving threads have precedence over other programs since then
([stage 5](stage5_live.md#structure)). The first version was not enough: live on 23
December at 23:50, five minutes, ten computing threads for 30 s from 178 s on, then again a
virtual machine and emulators. After the ten threads several seconds of signal of the
first HackRF were missing; with the other programs both lost more than half of the
signal from 240 s until the end. Before that the horizontal error was 6.2 m (median), 95 % below
11.9 m, height 3.1 m too low. The version with the time-constraint class followed on 24 December at 0:48.

## Live run with the time-constraint class (24 December 2026, 0:48)

Five minutes in the window, ten computing threads of other programs from 178 to 208 s, the
same test as an hour before:

| | 23:50, class “user interactive” | 0:48, time constraint |
|---|---|---|
| Dropped by the receiver | several seconds of the first HackRF after the load, much more with the other programs later | 0 s in the whole run |
| Lost before the receiver | several pieces | one piece of 33 ms at the start of the load |
| Longest time without a position | no position any more after the load | 1.9 s |

* At the lost piece all twelve satellites were back within 0.5 s; the length of the gap was
  taken from the pilot codes. The tie moved by 1.27 ms, because the two HackRFs lost pieces
  of different length, and was found afresh 2 s later.
* First position after 69.8 s. Horizontal error 7.7 m (median), 95 % below 21 m, height
  11.4 m too low (median): higher than in the evening runs; the cause is explained in the
  next section.
* The virtual machine that had taken most of the time in the runs before did not run
  during this one.

## Weak satellites and the offset of the second HackRF (24 December 2026)

In the run of 0:48 the height was 11 m too low. The solution keeps one offset for the
second HackRF, what the tie leaves over. It came from the snapshot, in which every
satellite counts alike and the pseudoranges are not smoothed. G09 on L2C, with 22 dB-Hz
about 10 m off, moved it by 3–12 m, and the position went with it. The offset is now
computed from the smoothed pseudoranges, weighted by C/N0.

| Median error | before | now |
|---|---|---|
| Recording of 21 December, 10 min: horizontal / 3D | 7.1 / 12.7 m | 5.6 / 7.9 m |
| the same, 95 %: horizontal / 3D | 19.3 / 27.1 m | 15.1 / 17.2 m |

For the live runs there is no recording. Refitting their stored residuals with a free
offset, every epoch by itself, shows what the offset costs (3D, median):

| Live run | as computed | offset free, weighted |
|---|---|---|
| 23 December 14:27 | 12.7 m | 11.7 m |
| 23 December 15:35 | 7.5 m | 5.9 m |
| 23 December 16:45 | 9.8 m | 10.5 m |
| 23 December 23:50 | 7.6 m | 5.4 m |
| 24 December 0:48 | 15.1 m | 4.7 m |

A second fault showed up on the way: live, the C/N0 of the newest block is often not
computed yet (with Galileo, by the length of its blocks, at about every third epoch). The satellite then counted like
a strong one (45 dB-Hz). Now the last value counts. This concerns every live run, also with one
HackRF; how much it changes there was not measured.

## Live run with the weighted offset (24 December 2026, 14:33)

Ten minutes in the window, both HackRFs, no artificial load.

* **Position until 480 s, undisturbed:** 420 epochs with up to 15 satellites, first position
  after 59.8 s. Horizontal error 2.9 m (median), 95 % below 9.0 m, height 5.1 m too low.
  It is the smallest median of the live runs with two HackRFs so far. The satellites
  differ from run to run, so this alone does not prove the change.
* **The offset fits now:** a refit of the residuals with a free offset moves it by 0–4 m until
  480 s (3–12 m in the run of 0:48) and does not improve the position any more. What is left of
  the height error therefore has another cause.
* **Signal lost again:** 18.6 s from 480 to 570 s, while a virtual machine, three emulators and
  other programs ran. The time-constraint class did not prevent this. The horizontal
  error rose to 11.4 m (median), at most 42.5 m, and the longest time without a position was
  4.8 s. The first part of the loss (480 to 500 s) came under light load and hit both
  HackRFs at once.
* **Possible causes.** Afterwards, with pretended HackRFs, macOS put the program with
  all its child processes to the lowest priority as soon as its window had been in the
  background for a while, and the signal was lost in the same way. The receiver now prevents
  this ([stage 5](stage5_live.md)). The priorities were not recorded during the live run, so
  it is not proven that this was the cause there. It is plausible for some of the earlier
  losses as well, because the computer was used for other work during some runs. The next run
  showed a second possible cause.

## Live run with the window covered (24 December 2026, 16:49)

Ten minutes, both HackRFs, the window covered from 25 s on. Every half second the priority and
computing time of the threads were recorded. A virtual machine, emulators and tests of
other programs ran for part of the time.

* **App Nap stayed away:** the computing threads kept the time-constraint class for the whole
  run, and the process hardly ever waited for a core.
* **Signal lost all the same:** from 471 s on the receiver dropped 11.6 s of each HackRF;
  about another 3 s of each were missing before the receiver. The longest time without a
  position was 19.0 s.
* **Cause: the process itself is at its limit.** Python runs the threads of a process on one core
  at a time. The window needed about 0.3 of it, tracking and the other threads about 0.65.
  Together they rose from 0.67 in the first minute to 1.0 shortly before the loss.
  Other programs on all cores then make every step slower, and there is nothing left
  to make up for it. More precedence cannot help here. Since then the window needs far less
  ([stage 5](stage5_live.md)); the next live run shows that this alone is not enough.
* **Position until 480 s:** 414 epochs with up to 12 satellites, first position after 59.8 s.
  Horizontal error 6.0 m (median), 95 % below 14.1 m, height 5.3 m too low. Afterwards 15.1 m
  horizontally (median) with fewer satellites.

## Live run with the lighter window (24 December 2026, 21:02)

Same setup: ten minutes, both HackRFs, window covered from 25 s on. Beside it ran a virtual
machine, compilers and tests of other programs, from about 390 s on nearly without a break.

* **The window is lighter in the live run as well:** 0.08 to 0.13 of a core instead of
  0.28 to 0.33.
* **Far more signal lost all the same:** the receiver dropped about 43.5 s of each HackRF, the
  first 0.1 s at 406 s, most of it from 440 s on. For HackRF A another 11.6 s were missing before
  the receiver. The longest time without a position was 100.4 s.
* **Cause: the same tracking takes longer on a busy computer.** The precedence held, and the
  process hardly ever waited for a core. But the computing time of the receiver rose with the
  load of the other programs:

| 120 to 400 s, load of other programs | receiver (share of one core) | whole process |
|---|---|---|
| below 2 cores | 0.55 | 0.64 |
| 2 to 4 cores | 0.61 | 0.73 |
| 4 to 6 cores | 0.65 | 0.76 |
| above 6 cores | 0.82 | 0.96 |

  From 400 to 470 s it was 0.90, and 1.05 with the window. Why a core gets less done then
  (shared caches and memory, lower clock) was not measured.
* **What follows:** both HackRFs are tracked one after the other in the same thread. Moving
  only the window to another process would gain about 0.1 of a core, too little. Tracking each
  HackRF in a process of its own shares the load between two cores. Built since then
  ([below](#second-hackrf-in-its-own-process-24-december-2026)).
* **Position before the loss (until 446 s):** 376 epochs with up to 11 satellites, first
  position after 70.8 s. Horizontal error 3.1 m (median), 95 % below 9.2 m, height 1.8 m too
  low. After 480 s only 19 positions.

## Second HackRF in its own process (24 December 2026)

Checked with the recordings of 21 December, played back by a stand-in for `hackrf_transfer`
in real time, the window covered; for 25 s other programs kept nearly all ten cores busy.

| | main process | process of the second HackRF | dropped by the receiver |
|---|---|---|---|
| without load | 0.40 of a core (0.55 with one process) | 0.25 | 0 / 0 s |
| 8 threads that fill caches and memory | 0.52 | 0.28 | 0 / 0 s |
| 26 threads (10 of them memory) | – (satellites lost, see below) | – | 0 / 0 s |

* **8 threads:** nothing was missing before the receiver either, no satellite was lost to a gap.
* **26 threads:** `hackrf_transfer` itself no longer got a core in time. Between 1.1 and 1.6 s
  were reported missing before the receiver, in many pieces, and nearly all satellites were
  lost. It runs at normal priority, and another process cannot raise it. Since
  25 December the reader process receives through libhackrf itself
  ([stage 5](stage5_live.md#structure)). The same load again, with a stand-in for the library
  that plays back the same recordings and has the room of the real one (4 blocks of 262144
  bytes): 0 s lost on both, before the receiver and in it, all ten cores busy (9.9), main
  process 0.44 of a core, second one 0.24. Of 11 satellites one weak one was lost (G04 on
  L2C, 23 dB-Hz). One run, without a real HackRF.
* **Position:** 240 s in real time, first position after 62.8 s, then one every second without
  a break (177). Horizontal error 2.0 m (median), 95 % below 6.2 m, height 0.3 m too low.

## Live run with two processes (24 December 2026, 22:23)

Ten minutes, both HackRFs, window covered from 25 s on, same setup as at 21:02.

* **Nothing lost:** neither the receiver nor the way to it lost samples on either HackRF. First
  position after 36.8 s, then 569 without a break, one per second, with up to 13 satellites.
* **Computing time:** main process 0.34 to 0.41 of a core over the whole run, 0.09 of it for
  the window; process of the second HackRF 0.36 on average.
* **Not a test under heavy load:** other programs used only about 1.5 cores, against 5.7
  during the losses at 21:02. That the reserve is enough then has been shown only
  with the recordings.
* **Position:** horizontal error 4.8 m (median) until 480 s and 4.4 m afterwards. The height was
  7.3 m too low, afterwards 10.3 m; the cause of this is still open.

## Live run with direct reading through libhackrf (25 December 2026, 15:27)

First run with two real HackRFs in which the reader processes receive through libhackrf;
no `hackrf_transfer` ran. Ten minutes in the interface, HackRF A on L2C, B on L1/E1, 4 MS/s,
antennas indoors at the window. Other programs took 2.6 cores in the median and up to 7.5
(24 December, 23:40: 0.8 and 1.8).

| | 24 December, 23:40 | 25 December, 15:27 |
|---|---|---|
| Reading | `hackrf_transfer` | libhackrf |
| Samples lost A / B | 0 / 0 s | 0 / 0 s |
| First position | 38.8 s | 64.8 s |
| Positions, gaps | 568, none | 542, none |
| Horizontal error to 480 s, median / 95 % | 3.3 / 8.6 m | 4.4 / 7.6 m |
| Height error to 480 s, median | −3.3 m | −0.7 m |
| Level of HackRF A | −28.1 … −28.4 dBFS | −30.8 … −31.0 dBFS shown, 3 dB too low (see below) |

* The satellites differ between the runs, so the errors do not compare the ways of reading.
* The first position came later because A got its ephemerides only at 64.7 s; the tie of
  the two HackRFs followed at 69.0 s. Earlier runs needed 37 to 70 s.
* One satellite was lost, the weak G04 L2C (24 dB-Hz).
* Stop took 0.5 s, a second start and closing the window while receiving worked.
* **The level of HackRF A looked 2.6 dB lower** than on the evening before. It was only the
  display: `hackrf_transfer` counts I² + Q², the new code counted the mean of the two, 3 dB
  less. Corrected. Checked by receiving with both HackRFs through both ways in turn, 5 s each,
  twice; level (I² + Q²) computed from the samples:

  | | `hackrf_transfer` | libhackrf |
  |---|---|---|
  | HackRF A, L2C | −28.46 / −28.45 dBFS | −28.47 / −28.35 dBFS |
  | HackRF B, L1 | −26.17 / −26.15 dBFS | −26.16 / −26.17 dBFS |

  The edges of the spectrum agree within 0.1 dB too, so gains, filter and antenna power
  work the same in both ways.

## Live run with the cheaper tracking (26 December 2026, 14:24)

Ten minutes on the command line, HackRF A on L2C, B on L1/E1, 4 MS/s, antennas indoors at the
window; the first run with two HackRFs in which the code replicas are used again
([stage 2](stage2_tracking.md)).

* **The first attempt ended at the start:** since the commit of 25 December, 22:25 (search process
  started in advance) no live run with two real HackRFs was possible. The tests had only replays.
  Corrected, with a test that goes through the whole run with two stand-ins for the HackRF.
* **Nothing lost** on either HackRF. The five L2C satellites were held to the end; of those of B the
  two weakest (G26, G28, 26 to 30 dB-Hz) were lost.
* **Position:** first after 62.8 s, then 538 without a break. Horizontal error 5.9 m in the median, 95 % within
  14.8 m; height error −0.7 m in the median.
* **Computing load of the main process:** 32 to 35 % of a core in quiet minutes, 90 to 100 % while three
  emulators took 5 to 7 cores. The Mac lowers the clock then ([stage 7](stage7_beidou.md)). It was
  just enough; there is no reserve left in this state.
* **Satellite status:** both processes wrote the same file; the second HackRF now has its own,
  `satstatus_b.json`.

## Live run under load with the cheaper decoding (26 December 2026, 17:04)

Same setup as at 14:24, ten minutes; L2C messages decoded one at a time ([stage 15](stage15_l2c.md)). Six
computing threads of our own took six cores from 180 to 420 s.

| Main process, share of a core | 14:24 | 17:04 |
|---|---|---|
| Quiet minutes | 32–35 % | 25–26 % |
| Other programs at 5 to 7 cores | 90–100 % | 28 % in the mean, at most 42 % |

* The load was not the same: three emulators at 14:24, plain computing at 17:04. A held five L2C satellites then,
  four now.
* Nothing lost on either HackRF. First position after 59.8 s, then 540 without a break; horizontal error 4.9 m in the
  median, 15.3 m for 95 %. The height was 7.9 m too low in the median, cause open.
* The weak G18 L2C (25 to 28 dB-Hz) was lost twice.

## Why is the height too low?

In 14 live runs with two HackRFs from 21 to 24 December 2026 the height was 3.7 m too low on
average (median of each run; scatter from run to run 3.5 m, range −11.0 to +3.6 m). Runs with
PDOP above 6 are left out.

| Cause | Evidence | Share |
|---|---|---|
| Ionosphere model (Klobuchar) too long | difference to CODE's map of 22 December, put through the geometry of each run | −0.6 to −3.5 m, mean −1.8 m, most at night |
| Reflections at the window | the same satellite on L1 and L2C at the same moment: the difference scatters by 3.4 m from satellite to satellite, 2.4 m per signal | no fixed sign; enough for the scatter from run to run |
| Reference height | map and estimated height of the antenna above ground | uncertain by 2 to 3 m |

* **Fixed:** all satellites now use NeQuick G once Galileo's coefficients are received
  ([stage 6](stage6_galileo.md#ionosphere-nequick-g)). Until then the coefficients received
  by the second HackRF never reached the first one, which computes the position: every run with
  two HackRFs used Klobuchar throughout. Recalculated for the 14 runs the mean goes from −3.7
  to −2.9 m, at night by 2 to 3 m. With the map itself it would be −1.9 m.
* **What remains**, −1.9 ± 0.9 m, is within the uncertainty of the reference height. It is not
  corrected: a fixed offset would only fit this window.
* **Limits:** the map is that of 22 December for all days. The troposphere model is right to a
  few decimetres and was not changed.
* **Replay** of the recordings of 21 December (15:18 UTC, 300 s, the same course with both
  models): no gain at this time of day. Horizontal error on average about 0.5 m larger with
  NeQuick G, height up to 4.5 m higher at the start and equal at the end, residuals 1.75 instead of
  1.42 m. A gain is expected in the evening and at night.
* **Live run** of 24 December, 22:41 UTC, 10 minutes with both HackRFs: the coefficients came
  from the second HackRF after 42 s and were used from then on. 568 positions without a gap, 0 s
  lost on both, first position after 38.8 s. Median height error after the switch −3.5 m;
  recalculated for the same positions with Klobuchar it would be −5.1 m, with the map −3.3 m. Up
  to 480 s: horizontal error 3.3 m (median) and 8.6 m (95 %), height −3.3 m. One run: the size of
  the gain is calculated, not measured side by side, and the first two minutes were still
  about 11 m too low.
* **Found on the way:** two real-time replays of the same recording differed by about 4 m to the
  east for more than two minutes. One had its first position 10 s earlier, with PDOP 22. The start
  is not the reason: the filter was started at different epochs of the same recording
  (deterministic replay), also with PDOP 22, and after 15 to 30 s all starts agree to 1 to 2 m.
  Smoothing window, process noise and a noise that shrinks with the smoothing change the error
  of the first minute by less than 1 m. Only this one recording was examined.
* **Why two real-time replays differ:** most likely because the satellites do not join at the
  same moment. How long a search takes depends on the load of the computer: in two further
  replays the Galileo satellites were found after 16 s and after 61 s. (These two ran side by
  side, which overloaded the computer from 126 s on; only the time before was used.) The effect
  was calculated with the measurements of the deterministic replay, 20 runs in which the
  L1/E1 satellites join at random between 50 and 80 s:

  | Time in the recording | Largest difference between the runs, east / north / up |
  |---|---|
  | 90–120 s | 5.1 / 3.6 / 7.2 m |
  | 120–150 s | 3.4 / 2.3 / 4.0 m |
  | 180–210 s | 2.3 / 1.5 / 1.8 m |
  | 240–300 s | 0.9 / 0.9 / 1.9 m |

  A satellite missing for good can do more: without E02 up to 5 m east and 7 m up, without G18
  on L2C up to 19 m east. The satellites of the first two replays were not stored, so
  for them this is the likely explanation, not a proof. It is no fault of the filter; nothing was
  changed.
* **Filter or single epochs?** On that recording a least-squares solution of every epoch with
  smoothed ranges was up to 1.3 m better than the filter from 60 s on. The averaged
  GPS–Galileo bias is not the reason: taken from smoothed ranges it made most intervals
  worse. The weighting by C/N0 is: with equal weights the filter was about as good. Two
  recordings on L1 with the old antenna do not confirm it. 3D error (RMS over several
  starts), 60–90 / 90–120 / 120–180 s after the start:

  | Recording | Filter, weighted by C/N0 | Filter, equal weights | Single epochs |
  |---|---|---|---|
  | 21 December, L2C and L1/E1 | 7.6 / 6.4 / 7.1 m | 6.7 / 5.4 / 5.9 m | 6.3 / 5.6 / 6.4 m |
  | 14 December, L1/E1 | 11.6 / 6.1 / 7.1 m | 12.0 / 8.9 / 8.6 m | 10.8 / 11.4 / 8.0 m |
  | 11 December, L1/E1 | 32.5 / 34.2 / 48.1 m | 31.2 / 32.8 / 46.6 m | 28.4 / 34.3 / 46.0 m |

  No variant is better everywhere, so the weighting stays as it is. The recording of
  11 December is far off with every method (6 satellites) and says little about it.

### All bands compared (26 December 2026)

14 stored live runs from 17 to 26 December (PDOP up to 5.5, horizontal median within 6 m), with
one HackRF on L1, L5 or E5b and with two. For every run the range errors at the assumed place of the
antenna were computed from residuals and position, then one zenith delay per run was fitted.

| Runs | Median height error, mean of the runs | Fitted zenith delay | Range errors before → after the fit (RMS) |
|---|---|---|---|
| L1 (4) | −5.2 m | −2.3 m | 1.9 → 1.6 m |
| L5 band (4) | −7.2 m | −2.7 m | 1.4 → 0.8 m |
| E5b band (2) | −2.0 m | −1.1 m | 0.6 → 0.5 m |
| Two HackRFs (4) | −5.0 m | −1.1 m | 3.5 → 3.3 m |

* The fitted delay has the same sign in 13 of 14 runs and is of similar size on all bands. The
  ionosphere would be 1.8 times larger on L5 than on L1, so it can explain only a part.
* One metre of zenith delay moves the height by about 2 m at this window.
* **Not to be told apart:** a common delay and a wrong reference height fit about equally well
  (range errors differ by 0.1 m at most).
* The troposphere is applied once: synthetic signals, made with one troposphere, give the right
  position. That test uses the same formula, but its zenith value is right to a few decimetres.
* **Most likely** the reference height (map and an estimated height above ground) is a few
  metres too high, or signals from high up arrive late through the building. Neither is proven, and
  nothing was changed. The next step is to measure the height of the antenna above ground.

## Does the ionosphere explain the position error?

No. For three live runs of 22 December 2026 (from 11:02, 13:00 and 15:50 UTC, L2C and
L1/E1) the
delay of every satellite was taken from CODE's rapid map of that day and compared with the
GPS broadcast model (Klobuchar, which these runs also used for Galileo); the differences were put
through the geometry of each position.

* Slant delay (median): 2.4 to 2.9 m by the map, 3.2 to 4.4 m by the model.
* Position error caused by the difference: below 1 m horizontally, height 0.6 to 1.8 m too
  low. The real errors were 6 to 10 m horizontally and 3 to 6 m too low (medians).

So the ionosphere-free combination could not have helped much in these runs. More likely
are reflections at the window and the one-sided view.

The heights refer to the antenna: ground from a topographic map plus the height of the
antenna above it, right to a few metres. Of 29 live runs since 17 December the median
height was within 7 m of it in 22, the four long ones on L1 4 to 7 m too low. **When
entering the exact position, use the height of the antenna, not that of the ground.**
