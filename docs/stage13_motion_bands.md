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

* **Anchor:** 30 s after the first fix (the filter settles, weak first
  geometry), the median of the next 60 s of positions is the anchor
  ("anchor set – the antenna stands still").
* **Distance:** the horizontal distance of every single-epoch position from
  the anchor. Suspicious from 30 m, alarm from 60 m; with weak geometry the
  limit grows to 15 m × PDOP (alarm twice that), like the jump check.
* **Speed:** the slope of the horizontal positions over the last 30 s (at
  least 10 positions, median PDOP ≤ 5). Suspicious from 0.5 m/s, alarm from
  1.5 m/s. A spoofer that drags the position off slowly is noticed by its
  speed long before the distance limit: at 1 m/s within about 20 s.
* A finding needs 3 epochs in a row. The vertical is not judged (it
  scatters twice as much).

The noise of a fixed antenna stays far below: the live runs of December 2026
scattered by 0.2–0.6 m, single epochs by a few metres; the slope over 30 s
has a noise of about 0.06 m/s.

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

* **Anchor time:** the anchor is taken 90 s after the first fix. A spoofer
  that takes over before that becomes the anchor – here it came 8 s after.
  An exact position of the antenna (radar view) as anchor would close this
  gap.
* **Both bands spoofed:** in the FGI scenarios TG_DFMC, UT_DFMC and
  Meaconing_DFMC L5/E5a is spoofed too; then the bands may agree and only
  the fixed antenna check helps.
* **Slow and small:** a spoofer that stays below 30 m and 0.5 m/s is not
  seen by either check.
* **Second band live:** needs a second receiver and a multi-band antenna;
  so far only recordings.

## Tests

`tests/test_guard.py`: a fixed antenna moved by 70 m and on a 3 m/s circle
(alarm, jump check quiet); dragged off at 1 m/s (speed found within 30 s);
noise of 3 m and of 15 m at PDOP 6 over 900 s (quiet; without the setting
not active); a second band 6 m apart (normal) and 70 m apart (alarm); no
counterpart at the same time (not judged); reading `pos --json`.
