# Stage 13 – Fixed antenna and second band

Two guard checks that a real spoofing attack showed to be missing. In the
FGI-SpoofRepo scenario TG_SFMC (see "Real attack" in
`docs/stage6_guard.md`) a spoofer took over GPS L1 and Galileo E1 of a
fixed antenna after 137 s and moved the position by 70 m and then on a
circle at 3 m/s. The guard reported double peaks and strong signals, but
nothing about the position: a jump of 70 m stays below the jump limit of
300 m, and a locator square as reference is several kilometres wide. The L5
band of the same antenna, not spoofed, stayed within 0.2 m.

> **Receive only.** The attack is a public recording; GNSS-Lab never
> transmits.

## Stationary antenna (`motion`)

Setting *Fixed antenna* (tab 6), `gnsslab live --stationary`,
`gnsslab guard --stationary`. Off by default: in a car or when walking the
position moves by itself.

* **Position:** judged is the position of the Kalman filter, not the raw
  single epoch the other checks use.
* **Anchor:** from 30 s after the first fix, the first 60 s in which 90 % of
  the positions lie within 5 m at PDOP ≤ 5 ("anchor set – the antenna stands
  still"). With weak geometry there is no anchor and no judgement. When the
  PDOP later falls to 0.8 × that of the anchor and all is quiet, the anchor
  is taken anew.
* **Distance:** horizontal distance from the anchor. Suspicious from 30 m,
  alarm from 60 m; with weak geometry from 15 m × PDOP (alarm twice that),
  with the larger PDOP of anchor and epoch.
* **Speed:** the last 60 s are split into halves; the slower of the two
  slopes counts, and only if both point the same way. Suspicious from
  0.5 m/s, alarm from 1.5 m/s. A step of some metres, when a satellite comes
  or goes, shows in one half only; the slope is the median of all pairs, so
  single outliers do not count.
* A finding needs 3 epochs in a row. The vertical is not judged.

### First version: false findings (corrected 17 December 2026)

The first version judged the raw single epochs, took the slope over 30 s and
set the anchor a fixed 90 s after the first fix. This page claimed that the
noise stays far below the limits; that had only been tested with white
synthetic noise of 3 m. The first live run (17 December 2026, 60 min,
antenna fixed, PDOP 2.4–4.4) disproved it: **motion reported for 2091 of
3319 s**, 61 times suspicious and 10 times alarm, mostly by apparent speeds
of 0.5–0.8 m/s. The anchor, set at PDOP 3.6, lay 22 m off the later position.

The corrected check, fed with the 3377 filtered positions of that run:

| Case | Result |
|---|---|
| unchanged, started at 11 different times | no finding |
| dragged off at 0.7 / 1 / 3 m/s (added to the real positions) | suspicious after 28–54 s (anchor PDOP 3.6) or 15–50 s (PDOP 2.4) |
| dragged off at 0.3 m/s | first suspicious after about 2 min |
| 70 m jump plus 3 m/s | suspicious after 2–6 s, alarm after 3–21 s |
| 70 m jump alone, anchor at PDOP 3.6 | hardly seen: 92 s later, then normal again |

The rules were chosen with this run. An independent recording (11 December
2026, replayed live, anchor at PDOP 3.6) stayed quiet too, but it only offers
65 s after the anchor.

### Live runs with the corrected check (18 December 2026)

Two 60-min runs with the SparkFun SPK6618H at the window:

| Run | Result |
|---|---|
| GPS and B1I, 3570 positions, 3 data gaps | no finding |
| all systems, 3542 positions, 6 data gaps | once suspicious for 12 s at 3272 s: 1 m from the anchor, 0.7 m/s |

The finding came after two data gaps (3208 and 3244 s). After each gap the
satellites come back one by one; with 5–7 of them (PDOP 9–47) the filtered
position ran 12 m off and, after the second gap, back from the other side.
Both halves of the 60-s window moved the same way – the pattern of a real
motion. Since then the check **pauses after a data gap** until all its
satellites are back plus 20 s (at most 60 s) and starts a new window. Fed
with the positions and gaps of that run, it reports nothing; without the
pause it reports the same 0.7 m/s at 3272 s.

The third live run with few satellites (L5 band, 19 December 2026) gave one
more false finding: with a new set of satellites at PDOP 70–80 the filtered
position lay 88 m from the anchor and ran back at 0.7 m/s. Above **PDOP 20**
the check therefore does not judge ("not judged (weak geometry)") and starts
a new window 20 s after the geometry has become better. The positions of that
run, replayed: 23 s of findings before, none now. The price: while the
geometry is that weak, a real motion is not reported either.

## Second band (`cross_band`)

`gnsslab guard L1FILE --second-band L5.json`, where `L5.json` holds the
positions of a second band of the same antenna (`gnsslab pos --json` of the
L5 recording; the name, e.g. "L5 band (B2a, E5a)", comes from the
satellites in it). A spoofer that only covers L1/E1 moves one band; the
other stays where the antenna is.

* The guard looks for the position of the other band at the same GPS time
  (at most 0.6 s apart); without one there is no judgement.
* The horizontal distance counts: suspicious from 20 m, alarm from 50 m, at
  least 15 m × PDOP; 3 epochs in a row. The text also names the height
  difference.
* Bands of one antenna differ by a few metres (receiver biases, different
  satellites): before the attack the FGI recording showed 6 m.

Live this needs two receivers at the same antenna at the same time, e.g. two
HackRF One behind a splitter, one on L1 and one on L5 – with a multi-band
antenna. `Guard.second_band(t_gps, ecef, name)` takes the positions of the
second receiver one by one; the live hand-over is a future step.

## Result with the real attack

**Corrected fixed-antenna check (17 December 2026):** alarm at 140.1 s, 79 m
from the anchor – 3 s after the takeover, 1 s later than the first version –
and to the end of the recording; nothing before. Result: *Spoofing – alarm*.

The table shows the run of 14 December 2026 with the first version, together
with the second band check, which is unchanged.

```bash
python -I tools/convert_fgi_l1.py TGS_L1_E1.dat fgi_l1.bin 389
python -I tools/convert_fgi_l5.py TGS_L5_E5a.dat fgi_l5.bin 389
gnsslab pos fgi_l5.bin --fs 13e6 --fc 1176.45e6 --system l5+e5a+b2a --no-stored-drift \
    --reference '' --json l5.json
gnsslab guard fgi_l1.bin --fs 6.5e6 --reference KP20je --start-time 1696342722 \
    --stationary --second-band l5.json
```

| Time | Event |
|---|---|
| 15 s | double peaks alarm (PRN 22) – as before |
| 39 s | first position |
| 129 s | anchor set |
| 137 s | the spoofer moves the position (70 m east) |
| **139.1 s** | **Stationary antenna: alarm** – 71 m from the anchor, 1.0 m/s |
| **139.1 s** | **Second band: alarm** – 71 m from the L5 band (B2a, E5a) position, height −10 m |
| to 389 s | both stay at alarm while the position circles |

Result: *Spoofing – alarm* (before: *suspicious*, the position itself
without a finding). Before the attack both checks stayed at normal.

## Limits

* **Anchor time:** the anchor is taken 90 s after the first fix at the earliest. A spoofer
  that takes over before that becomes the anchor – here it came 8 s after.
  An exact position of the antenna (radar view) as anchor would close this
  gap.
* **Both bands spoofed:** in the FGI scenarios TG_DFMC, UT_DFMC and
  Meaconing_DFMC L5/E5a is spoofed too; then the bands may agree and only
  the fixed antenna check helps.
* **Data gaps:** after each one the check pauses for 20–60 s. A spoofer
  that causes gaps, or takes over right after one, gains that time; the
  distance check catches up when the pause ends.
* **Slow and small:** a spoofer that stays below 30 m and 0.5 m/s is not
  seen by either check.
* **Weak geometry:** with an anchor at PDOP 3.6 the limits are 54 / 108 m; a
  jump of 70 m can then pass the fixed antenna check.
* **Second band live:** needs a second receiver and a multi-band antenna;
  so far only recordings.

## Tests

`tests/test_guard.py`: a fixed antenna moved by 70 m and on a 3 m/s circle
(alarm, jump check quiet); dragged off at 1 m/s; raw scatter of 10 m with a
slowly wandering filtered position and a 12 m step over 900 s (quiet); a
single outlier of 2.7 km; two data gaps with the position running off and
back (quiet with the gaps known, found without them; a real motion after a
gap still found); no anchor at weak geometry, a better one later;
a second band 6 m apart (normal) and 70 m apart (alarm); no
counterpart at the same time (not judged); reading `pos --json`.
