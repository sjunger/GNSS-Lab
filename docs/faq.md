# FAQ – background questions

Short answers to questions that come up around GNSS-Lab: weather, space
weather, reception set-up, signals and accuracy. The stage documents
explain the algorithms; this page covers the *why*.

---

## Weather and environment

### Does a thunderstorm affect the satellite signals?

Hardly the signals themselves; mainly the antenna and the receiver
around it.

* **Rain and clouds (troposphere).** At 1.2–1.6 GHz even heavy rain
  attenuates by only tenths of a dB. More important is the water vapour:
  it lengthens the signal path (the "wet" part of the tropospheric delay,
  typically 5–30 cm in the zenith, somewhat more and patchier under a
  thunderstorm). GNSS-Lab uses a standard atmosphere and cannot follow it;
  with code positions at metre level it disappears in the noise.
* **Ionosphere.** A single thunderstorm changes the electron density only a
  little and locally. Research reports small travelling TEC waves above
  large storm cells, of the order of a tenth of a TECU, i.e. millimetres to
  centimetres on L1. A solar storm is orders of magnitude stronger (see
  below), even though both are colloquially called a "storm".
* **Lightning.** A stroke radiates over a wide band, but most of its energy
  lies in the kHz to MHz range. At 1.5 GHz so little arrives that at most a
  single very short spike shows up in the noise.
* **What can be noticed.** A wet antenna (water film, snow or ice on the
  housing) costs some C/N0 and can shift the phase centre slightly. Wet
  foliage and walls nearby strengthen multipath.
* **Safety.** With an outdoor antenna, disconnect the antenna cable from
  the HackRF and the computer during a thunderstorm. A nearby strike
  couples overvoltage into the coax – that is the real risk.

To try it: record during a thunderstorm and compare C/N0 and the position
spread with a fair-weather recording. Apart from a wet antenna, little
difference is to be expected.

### Do rain, snow or fog matter otherwise?

Fog and light rain: no measurable effect at L-band. Snow or ice *on the
antenna* attenuates by a few dB and is the most common weather effect in
practice. Wet trees between antenna and satellite attenuate noticeably more
than dry ones.

### Does temperature matter?

For the receiver, yes: the HackRF's TCXO drifts with temperature. GNSS-Lab
measures the oscillator error continuously (a common Doppler offset of all
satellites, typically around +0.3…+1.5 ppm) and estimates the clock drift in
the position solution, so slow changes are absorbed. Fast temperature jumps
(sun on the device, a fan switching on) show up as a changing clock drift.

---

## Ionosphere and space weather

### What does the ionosphere do to the signals?

The free electrons between about 60 and 1000 km delay the code (and advance
the carrier phase) in proportion to the total electron content (TEC) along
the path and to 1/f². 1 TECU (10¹⁶ electrons/m²) is 0.16 m on L1 and 0.17 m
on B1I. In the zenith over Central Europe typical values are 5–30 TECU,
at low elevation three times more. A single-frequency receiver can only use a
model: Klobuchar (GPS, BeiDou D1), NeQuick G (from Galileo, used for all
systems once received), BDGIM (BeiDou B-CNAV1) or the EGNOS grid.

### How good is BDGIM compared with a real ionosphere map?

Compared with CODE's final global ionosphere map (11 December 2026,
16–19 UTC, 35–70° N, −10…30° E): BDGIM lies on average 1.4 TECU below the
map, RMS 2.1 TECU – about 0.3 m on L1; Galileo's NeQuick G lies 2.0 TECU
above it, RMS 3.3 TECU (0.5 m). Klobuchar from the same day overestimates
the European evening by 12 TECU (GPS) and 7 TECU (BeiDou D1).
The tool `tools/iono_vs_ionex.py` repeats the comparison for any IONEX file
(see [stage 7](stage7_beidou.md)).

### What happens during a solar storm?

A geomagnetic storm can raise the TEC by tens of TECU within hours and
create irregularities. The broadcast models do not follow it: position
errors of several metres up to tens of metres are possible. In addition,
**scintillation** (fast fluctuations of amplitude and phase) can make the
PLL lose lock – in Central Europe rare, at high and equatorial latitudes
common. A strong solar radio burst can also raise the noise floor at L-band
and lower the C/N0 of all satellites at once on the day side.

### Does GNSS-Lab use the Kp index or the solar wind?

Yes, as context and for weighting, not as a correction (stage 8, see
[stage8_spaceweather.md](stage8_spaceweather.md)). `gnsslab spaceweather
fetch` loads the current values of the NOAA SWPC on request. After that,
`pos`, `live` and the guard show the conditions at the time of the
measurement. In a geomagnetic storm the Kalman filter trusts the ionosphere
model less at low elevation, and the guard names a storm or a flare as a
possible cause of satellite losses.

### Do the Sun or Moon in the antenna's view matter?

The quiet Sun adds a little noise when it is in the antenna pattern – not
measurable with a patch antenna. The Moon: no.

---

## Reception set-up

### Why does reception through a window work at all – and what does it cost?

Normal window glass attenuates L-band by only 1–3 dB. Coated
(low-emissivity) glass, metallised films and reinforced concrete
attenuate far more. The larger effect is the geometry: only part of the sky
is visible, which raises the DOP (PDOP 3–6 instead of 1.5–2) and favours
reflections from the walls opposite. Satellites that are missing in one
direction are usually blocked, not wrongly predicted.

### When is a good time for a live run?

Tab 8 · Sky forecast (or `gnsslab sky`) shows the satellites and the geometry of the next
hours, calculated from the almanacs of earlier live runs, without internet. Behind a window
enter the part of the sky it faces, e.g. azimuth 180° to 360° for the west: GPS, Galileo and
BeiDou together nearly always have enough satellites there, GLONASS alone often only for some
minutes. For GPS L2C and L5 only satellites of the blocks that send them are listed
(received with GPS L1 within 12.5 minutes, else NAVCEN's table: run `gnsslab satstatus` once), for B1C and B2a only BeiDou-3.

Better than an azimuth range: let it learn the view from your own live runs, walls and trees
included – `gnsslab sky --learn RESULT.json …` with the files of `gnsslab live --json`, or
*Learn* in tab 8; afterwards `--view` or the box *Learned view*. For every five minutes of a run it
compares which satellites were up with those used in the position. A few hours spread over the
day are needed; a direction no satellite has stood in counts as free. A satellite may also be
missing because all channels were taken, so the view is rather too narrow than too wide. Only
counts per direction are kept, no position. `gnsslab sky --auto-learn on` or *Learn* → *After
every live run in tab 6* adds each further run by itself (not replays). After moving the antenna: *Forget the learned view*.

### Which gain settings make sense?

The recording level should be well below full scale, about −30 to −35
dBFS: GNSS signals lie below the noise anyway, and headroom protects
against strong interferers. With an active antenna (antenna power on),
LNA 32 dB and VGA 20–30 dB are a good start; the HackRF's RF amplifier
(`--amp`) is usually not needed and only increases the risk of overload by
mobile and DVB-T signals.

### Why must the antenna power be switched off for a passive antenna?

The HackRF supplies 3.3 V on the antenna connector ("bias tee") for active
antennas. A passive antenna, an attenuator or a DC-short at the input does
not need it and in the worst case short-circuits it.

### Why is the wideband recording 20 MS/s and not 4 MS/s?

GPS L1 / Galileo E1 / BeiDou B1C share 1575.42 MHz; BeiDou B1I lies at
1561.098 MHz, 14.3 MHz lower. One recording centred at 1568.259 MHz with
20 MS/s and a 20 MHz baseband filter covers both; `gnsslab split` cuts it
digitally into two 4 MS/s bands with a common sample clock. Without an
explicit 20 MHz filter the HackRF would choose 15 MHz and cut the bands.
20 MS/s means 40 MB/s – about 9.6 GB for 4 minutes.

### Can a recording lose samples?

Yes, at high sample rates. The HackRF streams over USB 2.0; at 20 MS/s
(40 MB/s) a busy computer or a slow disk can make the HackRF drop a
block now and then. The file looks normal (level and spectrum unchanged),
but from that point all satellites are shifted by the same amount: every
channel loses lock at the same moment. In the first wideband recording
(240 s) this happened three times. At 4 MS/s (8 MB/s) it has not been
observed. Remedies: close other programs, record to the internal SSD, keep
recordings short, and process clean sections with `--skip` and
`--duration`.

---

## Signals and systems

### Are the BeiDou GEO satellites (C01–C05, C59–C63) decoded on B1I?

Yes, as a **beta** feature, checked with one real recording from Shanghai
(60 s, 2017: all five GEOs decoded). They broadcast the D2
message: 500 bit/s, 2 ms bits, no Neumann-Hoffman code. GNSS-Lab decodes
their own orbit and clock (subframe 1, 30 s for a complete set) and the
regional service: the equivalent clock corrections Δt with UDRE/RURA for
the BeiDou satellites (added to the B1I pseudoranges) and the ionospheric
grid over 70–145° E, 7.5–55° N (used for all signals whose pierce point lies
in it). `--no-d2` switches the corrections off. From Central Europe only C05
stands a little above the horizon (about 14°), so the decoder could only be
checked against the ICD and with synthetic signals – see
docs/stage7_beidou.md. In Asia and the Pacific the GEOs stand high; reports
from there are welcome.

### Why does GLONASS need its own recording?

GLONASS L1 lies at 1598–1606 MHz, more than 20 MHz above GPS L1 – beyond the
bandwidth of one HackRF. GNSS-Lab records it on its own (`gnsslab record
--glonass`: 10 MS/s at 1601.71875 MHz) and computes a GLONASS-only position.
Both at once would need a second HackRF with a shared clock. GLONASS also
works differently: one code for all satellites, each on its own frequency
(FDMA), and the orbit is broadcast as position and velocity that the
receiver integrates – see docs/stage9_glonass.md.

### What does the L5 band bring, and what does it need?

GPS L5, Galileo E5a and BeiDou B2a share the carrier 1176.45 MHz, so one
recording (`gnsslab record --band l5`, 20 MS/s) holds all three, and
`gnsslab pos FILE --system l5+e5a+b2a` computes a joint position, live
too (`gnsslab live --system l5+e5a+b2a`, 10 MS/s). The
signals have ten times the chip rate of L1 C/A (sharper code, better against
multipath) and secondary codes on every 1-ms code period. The antenna used
for development covers only 1561–1602 MHz: real L5 signals need a
multi-band antenna, and a dual-frequency (ionosphere-free) position a second
HackRF. So far stage 10 is tested with synthetic signals – see
docs/stage10_l5.md.

### Why is GPS L5 received but not used for the position?

Because the satellites say so themselves. Every GPS satellite sends a health
flag for its L5 signal in its own message (CNAV type 10), and in all
recordings and live runs up to December 2026 it was set to "unhealthy": GPS L5
has not been declared operational yet.

- **What GNSS-Lab does:** it finds and tracks the satellites and decodes their
  messages, but leaves them out of the position and reports "satellite flagged
  unhealthy – not used". In a live run they may be released when the computer
  is busy.
- **This is not a fault** of the receiver, the antenna or the reception. There is
  deliberately no option to use them anyway.
- **The L5 band still gives a position**, from Galileo E5a and BeiDou B2a. At
  least four of their satellites are needed, so the first position can take longer.
- **When it changes:** as soon as a satellite sends the flag as healthy, it is used,
  without any change to GNSS-Lab. GPS L1 is not affected; it has a flag of its own.

### Why does BeiDou time need "+14 s"?

BeiDou time (BDT) started on 1 January 2006 and, like GPS time, has no leap
seconds; at that date GPS was already 14 s ahead of UTC. Hence
BDT = GPS time − 14 s (plus a few nanoseconds, broadcast as BGTO on B1C).

### Why does each system get its own receiver bias?

The signals travel through different filters, cables and – in the HackRF –
slightly different group delays; in addition the system times are offset
by a few nanoseconds. GNSS-Lab therefore estimates one bias each for
Galileo, BeiDou B1C and BeiDou B1I against GPS (and would for GLONASS in a
mixed solution), in the L5 band one each for Galileo E5a and BeiDou B2a
against GPS L5 (a few metres up to ±10 m are
normal). B1I and B1C are different signals of the same satellites and have
different biases.

### What are "leap seconds" and where do they come from?

GPS time runs without leap seconds; UTC has them. The difference (18 s since
2017) is broadcast by GPS (subframe 4, page 18), Galileo (I/NAV word 6) and
BeiDou (D1 subframe 5 page 10, as BDT − UTC = 4 s). GNSS-Lab uses the first
one received, in this order.

---

## Accuracy

### How accurate is the position?

With a single frequency and broadcast corrections, a few metres
horizontally (residuals around 1–2 m RMS in good recordings), more in
height. Limits: ionosphere model (0.5–3 m), multipath, the geometry through
a window, and the orbit/clock errors of the broadcast ephemerides (about
1 m). Carrier smoothing and the Kalman filter reduce the noise, not these
systematic errors. EGNOS improves the ionosphere and the clocks.

### Why does the position wander when nothing moves?

Slowly changing errors – ionosphere, multipath as the satellites move,
switching between satellites – shift the solution by metres over minutes.
This is normal for a single-frequency code receiver and is not a sign of
spoofing; the guard (stage 6A) looks for other patterns (sudden jumps, equal
C/N0, clock steps). With *Fixed antenna* (stage 13) it does report a
position that leaves its anchor by 30 m or more (more with weak geometry), or
drifts at 0.5 m/s or faster for a minute.

---

## Safety and legal

### Does GNSS-Lab transmit anything?

No. GNSS-Lab only receives. Synthetic signals (including those from
gps-sdr-sim) are used exclusively as files and are never transmitted via
the HackRF – transmitting on GNSS frequencies is prohibited and dangerous
for others.

### Is my position published anywhere?

No. Everything is processed locally. The documentation shows only
statistics; screenshots come from synthetic recordings.

Three functions use the internet, all only when switched on: space weather
(`gnsslab spaceweather fetch` loads public indices, nothing is sent) and the
aircraft data of stage 11 (`gnsslab adsb`, `live --adsb`, check box
*Aircraft (online)*). That query has to name a region: it sends a point
rounded to 0.5° (about 55 km), nothing else. A third, the operators' status
pages of stage 12 (`gnsslab satstatus`, `live --satstatus-online`), sends
nothing but the request for the page.

### Can aircraft tell me whether there is jamming?

Yes, for the region. Every aircraft with ADS-B broadcasts how good its own
GNSS position is (NIC, NACp). Under jamming these values fall; aircraft at
10 km height see a jammer on the ground from hundreds of kilometres. Stage 11
fetches these values from the community networks adsb.lol or adsb.fi and
counts the share of degraded aircraft. Spoofing shows as implausible
positions. It is context for the guard, not proof: aircraft have better
antennas and filters, small local jammers are not seen by them, and at night
there is little traffic. See docs/stage11_adsb.md.

### How do I know whether a satellite is out of service?

Its own message says so: GPS, Galileo and BeiDou carry health flags, and
GNSS-Lab leaves a flagged satellite out of the position. Live it writes the
flags of every satellite to `satstatus.json`/`.txt` in the data folder.
The operators publish the status with the reason: NAVCEN for GPS (NANUs),
the GSC for Galileo (NAGUs). `gnsslab satstatus` reads both pages;
`live --satstatus-online` compares them with the signal – a satellite that
is healthy in the signal but out of service for its operator is a spoofing
hint. See docs/stage12_satstatus.md.
