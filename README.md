# GNSS-Lab

> **Experimental software.** GNSS-Lab is an experimental learning project,
> not a finished product. Results – positions, times, jamming and spoofing
> warnings, OSNMA authentication – can be wrong and must not be relied on for
> navigation, timing or any safety-related purpose. Interfaces and file
> formats may change at any time.

A GNSS receiver in Python (GPS L1 C/A; since stage 6B Galileo E1, since stage 7 BeiDou B1C and B1I,
since stage 9 GLONASS L1OF on its own band, since stage 10 the L5 band with GPS L5,
Galileo E5a and BeiDou B2a; since stage 11 the aircraft in the region as GNSS
observers for the guard, since stage 12 the satellite status of signal and operators,
since stage 13 guard checks for a fixed antenna and against a second band, since
stage 14 Galileo E5b and BeiDou B2b, since stage 15 GPS L2C),
built step by step, that processes IQ data
from a **HackRF One** – from the satellite search to your own position.
It is a learning project: every stage can be followed, visualised and tested
automatically with synthetic data (see [Inspiration](#inspiration)).

> **Receive only.** The synthetic signal generator writes files only.
> Generated GPS signals must never be transmitted.

**Manual:** [docs/GNSS-Lab-Manual.pdf](docs/GNSS-Lab-Manual.pdf) – user manual
(PDF, 27 pages) with installation, quick start, all tabs of the user interface
with screenshots, command line reference, live operation, guard, OSNMA, EGNOS and
troubleshooting.

## Screenshots

Live operation: position, sky view, channels and the jamming and spoofing
guard (replay of a synthetic recording):

![Tab 6 · Live](docs/images/live.png)

Tracking: navigation bits, signal strength, Doppler and PLL lock of all
channels:

![Tab 3 · Tracking](docs/images/tracking.png)

## Status

| Stage | Content | Status | Command |
|---|---|---|---|
| – | Recording with the HackRF (receive only) | done | `gnsslab record` |
| – | Check a recording (level, clipping, spectrum) | done | `gnsslab info` |
| – | Synthetic signal generator | done | `gnsslab synth` |
| – | User interface (Qt) for all stages so far | done | `gnsslab-gui` / desktop icon |
| 1 | Acquisition (satellite search) | done | `gnsslab acq` → [docs](docs/stage1_acquisition.md) |
| 2 | Tracking (DLL, FLL/PLL, bit sync) | done | `gnsslab track` → [docs](docs/stage2_tracking.md) |
| 3 | Navigation message (parity, TOW, week, ephemerides, clock) | done | `gnsslab nav` → [docs](docs/stage3_navigation.md) |
| 4 | Position (pseudoranges, corrections, DOP, locator, plausibility) | done | `gnsslab pos` → [docs](docs/stage4_position.md) |
| 5 | Live operation (continuous processing, position every second, ephemeris cache) | done | `gnsslab live` → [docs](docs/stage5_live.md) |
| 6A | Guard against jamming and spoofing | done | `gnsslab guard` → [docs](docs/stage6_guard.md) |
| 6C | Accuracy: Doppler velocity, carrier smoothing, Kalman filter | done | `gnsslab pos`/`live --solver` → [docs](docs/stage6_accuracy.md) |
| 6B | Galileo E1: codes, acquisition, tracking, I/NAV, common GPS + Galileo position, OSNMA, NeQuick G | done | `gnsslab pos --system both` → [docs](docs/stage6_galileo.md) |
| 6D | EGNOS/SBAS: corrections, ionospheric grid, protection levels (HPL/VPL) | done | `gnsslab sbas`, `pos --sbas`, `live --sbas` → [docs](docs/stage6_sbas.md), [message types](docs/sbas_message_types.md) |
| 7 | BeiDou B1C: Weil codes, acquisition, tracking, B-CNAV1 (BCH, LDPC), common GPS + Galileo + BeiDou position, live operation; BDGIM ionosphere, GPS–BeiDou bias, almanacs of all systems and a search prediction; BeiDou B1I (1561.098 MHz) from a 20 MS/s wideband recording, D1 message, D2 of the GEOs with the corrections and ionosphere grid over China (beta, checked with a real recording from Shanghai), also live (`--wide`) | done | `gnsslab pos`/`live --system all`, `record --wide`, `split`, `pos --b1i`, `live --wide` → [docs](docs/stage7_beidou.md) |
| 8 | Space weather: Kp, solar wind, X-ray flares and F10.7 as context of recordings, positions, live operation and the guard; ionosphere weighting in the Kalman filter; own measurements: S4, ΔTEC/ROTI from code minus carrier, B1C/B1I carrier pair | done | `gnsslab spaceweather`, `iono`, `pos`/`live` → [docs](docs/stage8_spaceweather.md) |
| 9 | GLONASS L1OF: 14 FDMA channels, 511-chip code, meander and time marks, strings with Hamming code, state-vector orbit (Runge-Kutta, PZ-90.02), GLONASS-only position from its own band recording (10 MS/s at 1601.71875 MHz), also live; almanac and search prediction, hot start from the computer clock; real signals decoded without bit errors (position from real signals still needs a fourth visible satellite) | done | `gnsslab record --glonass`, `pos`/`live --system glonass` → [docs](docs/stage9_glonass.md) |
| 10 | L5 band (1176.45 MHz): GPS L5 (IS-GPS-705J: I5/Q5 codes, NH10, CNAV), Galileo E5a (OS SIS ICD 2.1: E5a codes, CS20, F/NAV pages) and BeiDou B2a (BDS-SIS-ICD-B2a-1.0: Gold codes, 00010 and Weil secondary codes, B-CNAV2 with LDPC(96,48)) – tracking of the data components with secondary-code symbol sync, positions from each system alone or all three from one band recording, also live (10 MS/s) and in the user interface; tested with synthetic signals – real ones need a multi-band antenna | done | `gnsslab synth --l5 --e5a --b2a`, `pos`/`live --system l5+e5a+b2a` → [docs](docs/stage10_l5.md) |
| 11 | Aircraft as GNSS observers: online ADS-B data (adsb.lol, adsb.fi) of the region – share of aircraft whose NIC/NACp report degraded or lost GNSS as a regional jamming indicator, implausible aircraft positions as a spoofing indicator; two guard checks (context: alone at most "suspicious"), live with the HackRF and in the user interface; the query sends only a point rounded to 0.5° | done | `gnsslab adsb`, `live --adsb` → [docs](docs/stage11_adsb.md) |
| 12 | Satellite status: health of every satellite from its own message (GPS, Galileo HS/DVS, BeiDou) and the almanac, written live every minute to an info file (satstatus.json and .txt); opt-in the status pages of the operators – NAVCEN (GPS, latest NANU with its outage window) and GSC (Galileo, status and NAGU) – at most once an hour; a satellite healthy in its signal but not usable for its operator is a spoofing hint for the guard (check *Operator status*, suspicious at most). BeiDou: signal only | done | `gnsslab satstatus`, `live --satstatus-online` → [docs](docs/stage12_satstatus.md) |
| 13 | Fixed antenna and second band: two guard checks found with a real spoofing attack (FGI-SpoofRepo, TG_SFMC) – a fixed antenna (setting, `--stationary`) must not move away from its anchor (30/60 m) or drift (0.5/1.5 m/s); positions of a second band of the same antenna (`gnsslab pos --json` of the L5 recording, `guard --second-band`) must agree (20/50 m) – a spoofer of L1/E1 alone moves only one band | done | `live --stationary`, `guard --second-band` → [docs](docs/stage13_motion_bands.md) |
| 14 | E5b band (1207.14 MHz): Galileo E5b (E5b codes, CS4, I/NAV) and BeiDou B2b (BDS-SIS-ICD-B2b-1.0: Gold codes, B-CNAV3 with LDPC(162,81)) – position of each system alone or both from one band recording, also live (10 MS/s), in the gap search and in the user interface. Position from real signals with 4 + 4 satellites (19 December 2026); PPP-B2b not included | done | `gnsslab record --band e5b`, `--system e5b+b2b` → [docs](docs/stage14_e5b.md) |
| 15 | GPS L2C (1227.60 MHz, IS-GPS-200): CM and CL codes, tracking on the CL pilot, CNAV at 25 bit/s, position from a 4 MS/s recording, also live, in the gap search and in the user interface; after a data gap the CL code gives the time back at once. Real signals: ranges within 3 m; live position so far only with four satellites in poor geometry (error about 23 m) | done | `gnsslab record --band l2`, `--system l2c` → [docs](docs/stage15_l2c.md) |
| 16 | Two HackRFs at the same time, one position: each device its own band (e.g. L2C on the multi-band antenna and L1 on the old one), each its own clock – the second stream is tied to the first by the signals (start offset and crystal difference), no cable needed. **Synchronised HackRFs (common clock via CLKOUT → CLKIN): option `--sync`** – only the start offset is estimated, a clock that still drifts is detected. Clock drift stored per device. Option `--iono-free`: GPS on L1 and L2C/L5 as one ionosphere-free measurement (built; at the window site the noise outweighs the gain). Recordings: 8 satellites instead of 6, error 1.2 m instead of 14 m; live 10 min with 10–11 satellites and PDOP 2.3–2.8; the captured run: PDOP 21 → 2.7, 95 % of the errors 30 m → 15 m | done | `gnsslab pos A --second B`, `gnsslab live --second-system … --second-serial …`, GUI tab Live “Second HackRF” → [docs](docs/stage16_two_hackrfs.md) |
| 17 | Galileo E6 (1278.75 MHz) and the High Accuracy Service: E6-B/C codes (Codes Technical Note, © EU, used under its Authorisation), tracking on the E6-C pilot, C/NAV pages, HAS messages from the pages of several satellites (Reed-Solomon RS(255,32)), message type 1 – masks, orbit and clock corrections, code and phase biases. Checked against the example of the HAS ICD; real signals at the window (SPK6618H): 6 satellites, every page valid, HAS clock corrections every 10 s and orbit corrections of 49 GPS/Galileo satellites every 50 s. `gnsslab pos --has` applies them (orbit, clock, code biases for GPS L1 C/A, Galileo E1/E5b); real check with two HackRFs (E6 + L1/E1 at the same time): the position moves by under 1 m. Live from a second HackRF (10 min, 72 HAS messages applied) and in the user interface. Open: the gain, which needs free sky and a surveyed point | done | `gnsslab record --band e6`, `gnsslab has`, `pos --has`, `live --second-system e6` → [docs](docs/stage17_e6.md) |
| 18 | BeiDou PPP-B2b (BDS-SIS-ICD-PPP-B2b-1.0): the corrections of the BeiDou-3 GEOs in the E5b band – GEO codes, the B-CNAV3 frame (same LDPC matrix), message types 1–7 (mask, orbit, clock, code biases, URA), the IOD rules, applied in a position for GPS L1 C/A, BeiDou B1C, Galileo E1/E5b. **Synthetic signals only:** from Central Europe just one GEO (C60) rises above the horizon, by 1.7°; a real E5b recording shows none | done (synthetic) | `gnsslab pppb2b`, `pos --pppb2b` → [docs](docs/stage18_pppb2b.md) |
| 19 | BeiDou B3I (1268.52 MHz, BDS-SIS-ICD-B3I-1.0): Gold codes of 10.23 Mchip/s, D1 (MEO/IGSO) and D2 (GEO, beta) as on B1I, clock without T_GD, position, live with a reading process of its own, gap search, user interface. Real signals at the window (22 December 2026, SPK6618H): 4 satellites, 37–45 dB-Hz, position 11 m from the reference at PDOP 9.4. Live (10 min): nothing dropped, 544 positions, first after 56 s, 24 m (median) at PDOP 14–52. D2 synthetic only | done | `gnsslab record --band b3`, `--system b3i` → [docs](docs/stage19_b3i.md) |
| 20 | Own reception of aircraft (ADS-B, Mode S, 1090 MHz): demodulator, CRC, positions, velocity, call sign, NIC/NACp – live with a HackRF of its own or from a recording, map and table in the user interface. **Synthetic signals and published messages only**, first reception still to come; handed to the guard during a live run (`live --aircraft`) | in progress | `gnsslab aircraft` → [docs](docs/stage20_aircraft.md) |
| 21 | GLONASS L2OF (G2, 1246 MHz + k · 437.5 kHz, ICD edition 5.1): the code and the strings of L1OF on other carriers, clock with the L1–L2 delay Δτn of the message, position, live with a reading process of its own, gap search, user interface, pair check G1–G2 of the guard. Real signals at the window (26 December 2026, SPK6618H): 4 satellites, 31–39 dB-Hz, position 21 m from the reference at PDOP 12. Live (28 December 2026, 35 min): 1340 positions with four satellites, 14 m (median) from the reference horizontally | done | `gnsslab record --band g2`, `--system g2` → [docs](docs/stage21_g2.md) |
| 22 | BeiDou B2I (1207.14 MHz, in the E5b band): the older BeiDou-2 satellites, code and messages as on B1I, clock with T_GD2, position together with E5b and B2b from one recording, live, user interface. **Synthetic signals only**, compared with the ICD 2.0; first reception still to come | in progress | `gnsslab record --band e5b`, `--system e5b+b2b+b2i` → [docs](docs/stage22_b2i.md) |

Planned and possible extensions:

| Item | Content | Status |
|---|---|---|
| – | GLONASS position from real signals: the first recording (through a window) decoded three satellites without bit errors; a position needs a fourth – recording outdoors. | open |

> **Renamed.** Until December 2026 the project was called *GPS-Lab*. The
> command `gpslab` still works as an alias of `gnsslab`; settings, the
> ephemeris cache and the desktop shortcuts of the old name are taken over
> automatically (shortcuts: run `./install.sh` or
> `python -m gnsslab.desktop` once).

## Hardware

Setup used for development and for the recordings in the docs:

| Part | Used here | Notes |
|---|---|---|
| SDR | HackRF One with PortaPack H2 (in HackRF mode) | **A HackRF One with TCXO is required** (e.g. PortaPack H2 or a TCXO module). The free-running crystal (±20 ppm) drifts with temperature; tracking and the search ranges are tuned for a TCXO (±0.5…2 ppm). |
| Antenna | Maswell active GNSS antenna | 1561–1602 MHz (GPS L1, Galileo E1, GLONASS G1, BeiDou B1), RHCP, 5 dBic at zenith; LNA 28 ± 2 dB, noise figure ≤ 1.5 dB, 3–5 V, < 20 mA; 55 × 55 × 26.5 mm, IP67 |
| Multi-band antenna (since 17 December 2026) | SparkFun SPK6618H | 1150–1300 and 1520–1610 MHz, for all other bands; LNA 38 dB, 3–5.5 V, ≤ 48 mA – only just within the HackRF's bias tee; TNC connector. Gains that fit at a window: LNA 32 dB on L1 and GLONASS, 24 dB on the L5 band |
| Cable | 3 m RG174 (fixed to the antenna), SMA male | about 3 dB loss at L1, made up for by the antenna's LNA |
| Antenna power | bias tee of the HackRF, 3.3 V | on by default (`--no-antenna-power` switches it off) |
| Computer | MacBook Air M5 | |
| Second HackRF (stage 16, optional) | HackRF One with PortaPack, own TCXO | Two HackRFs work with or without a common clock: free-running is the default (no cable); **synchronised (CLKOUT → CLKIN) with `--sync`**. A PortaPack with TCXO may already use CLKIN – check before connecting a cable. |

Recommended alternative antenna: **u-blox ANN-MB1-00** (active, SMA).

The test location is a window with a clear view to the south-west, west and
north-west. That is enough for first results but sees only part of the sky:
often only 4–6 GPS satellites, PDOP 5 or worse. The EGNOS satellites stand
in the south at about 30° elevation (S136: azimuth 182°). An antenna outside with
a clear sky gives clearly better positions.

## Installation

You need **Python 3.9 or newer**. The install script does the rest: it
creates a virtual environment `.venv` in the project folder, installs the
packages (NumPy, SciPy, matplotlib, PySide6, pyqtgraph) and creates a
**GNSS-Lab** icon on the desktop.

| System | Get Python | Install | Start |
|---|---|---|---|
| macOS | `brew install python` or python.org | `./install.sh` | icon *GNSS-Lab* (desktop, Applications) or `./start.sh` |
| Linux | e.g. `sudo apt install python3 python3-venv` | `./install.sh` | icon *GNSS-Lab* (desktop, application menu) or `./start.sh` |
| Windows | python.org (tick “Add python.exe to PATH”) | `install.bat` (double click) | icon *GNSS-Lab* (desktop, start menu) or `start.bat` |

Options of `install.sh`: `--no-gui` (command line only, without Qt),
`--no-desktop` (no icon on the desktop). Remove the icons with
`.venv/bin/python -m gnsslab.desktop --remove`.

Note for Linux: if Qt reports an error about the platform plugin “xcb”,
system libraries are missing; on Debian/Ubuntu e.g. `sudo apt install
libxcb-cursor0 libxkbcommon-x11-0`.

Manual (development): `python3 -m venv .venv && .venv/bin/pip install -e ".[dev]"`.

## User interface and command line

The **user interface** guides you through the stages in eight tabs:

1. **Recording:** record with the HackRF (start/stop, live level), then level and spectrum.
2. **Satellite search:** bar chart, table and correlation surface.
3. **Tracking:** bits, C/N0, Doppler, lock and a detail view per channel.
4. **Navigation:** subframes, parity, GPS time, ephemerides and clock correction.
5. **Position:** coordinates, locator, DOP, sky view and plausibility check; with an exactly
   known antenna position a **radar view** of the deviation (diffuse cloud fading with age,
   newest fix red) – also in the live tab.
6. **Live:** HackRF reception (or replay) with channel list, sky view and a position every second,
   plus the guard's traffic light and check table against jamming and spoofing.
7. **Aircraft:** own reception of aircraft at 1090 MHz, map and table (stage 20).
8. **Sky forecast:** satellites, geometry (PDOP) and sky view of the next hours from the stored
   almanacs, also for a part of the sky only (a window) or with the view of the antenna
   learned from your own live runs – shows when a live run is worthwhile.

During a live run tabs 2–5 show their step of the running receiver on a page of their own
(switch *Recording | Live*); satellites of a second HackRF are marked (B).

*File → Generate test signal* creates a synthetic recording without any
hardware. The program remembers its settings and the last file opened.

The **command line** offers the same functions and is suited for scripts:
`gnsslab record | bands | live | guard | info | synth | acq | track | trackplot | nav | pos | sky`
(each with `--help`).

## Recording with the HackRF

In the user interface: tab **1 · Recording**, choose duration and gain,
**Start recording**. Sample rate and centre frequency come from the row at the
top. During the recording GNSS-Lab shows progress and level. Afterwards the
file is taken over and checked. On the command line:

```bash
gnsslab record gps_l1_60s.bin --duration 60          # LNA 32 dB, VGA 30 dB, antenna power on
```

GNSS-Lab needs the package `hackrf` for this (e.g. `brew install hackrf`) and **only
receives**: it reads through the library libhackrf, of which it uses receive functions only,
or without the library through `hackrf_transfer -r`. Commands with a transmit option
(`-t`, `-c`, `-x`, `-R`) are rejected before the start. A PortaPack must be in
HackRF mode. The antenna power (bias tee, 3.3 V) supplies an active antenna.
For ephemerides (stages 3/4) record at least 40 s, better 60 s (480 MB at 4 MS/s).

**Bands.** `gnsslab bands` lists the frequency plans GNSS-Lab knows, and
`gnsslab record --band NAME` (in the user interface: **Band**) sets sample rate,
centre and filter for one of them:

| Band | Centre | Rate | Signals | Status |
|---|---|---|---|---|
| `l1` | 1575.42 MHz | 4 MS/s | GPS L1 C/A, Galileo E1, BeiDou B1C, EGNOS | processed |
| `wide` | 1568.259 MHz | 20 MS/s | L1 band + BeiDou B1I (then `gnsslab split`) | processed |
| `glonass` | 1601.71875 MHz | 10 MS/s | GLONASS L1OF | processed |
| `l5` | 1176.45 MHz | 20 MS/s | GPS L5, Galileo E5a, BeiDou B2a (all processed, stage 10) | processed |
| `e5b` | 1207.14 MHz | 20 MS/s | Galileo E5b, BeiDou B2b (stage 14), BeiDou B2I (stage 22, synthetic only so far) | processed |
| `l2` | 1227.6 MHz | 4 MS/s | GPS L2C (stage 15) | processed |
| `g2` | 1245.78 MHz | 10 MS/s | GLONASS L2OF (stage 21) | processed |
| `b3` | 1268.52 MHz | 20 MS/s | BeiDou B3I (stage 19) | processed |
| `e6` | 1278.75 MHz | 12 MS/s | Galileo E6 (HAS) | `gnsslab has` (stage 17; no position yet) |

"Record only": the recording and the level check (`gnsslab info`, which names
the band) work; acquisition, tracking and navigation for these signals are
future stages. All bands below 1561 MHz need a multi-band antenna.

The equivalent command by hand:

```bash
hackrf_transfer -r gps_l1.bin -f 1575420000 -s 4000000 -a 0 -l 32 -g 30 -p 1 -n 240000000
```

Give the antenna as clear a view of the sky as possible. A TCXO (see
[Hardware](#hardware), ±0.5…2 ppm) keeps the frequency offset small – hence the
default Doppler search range is ±10 kHz. Without a TCXO (±20 ppm) the search can be
widened with `--doppler 40000`, but this is not supported: the free-running crystal
drifts with temperature.

## Quick start

```bash
gnsslab info ~/gps_l1.bin --plot          # check level and spectrum
gnsslab acq  ~/gps_l1.bin --plot          # search satellites
gnsslab acq  ~/gps_l1.bin --refine 400 --json results/acq.json
gnsslab track ~/gps_l1.bin --acq results/acq.json --plot   # track satellites
gnsslab nav ~/gps_l1.bin --json results/nav.json            # navigation message
gnsslab pos ~/gps_l1_60s.bin --plot                         # position (≥ 40 s recording)
gnsslab pos ~/gps_l1_60s.bin --solver ls --no-smoothing    # single epochs as in stage 4
gnsslab sky --system g2 --azimuth 180-360 --locator JO31jf # best times for a window to the west
gnsslab sky --learn ~/run1.json ~/run2.json                 # learn the view of the antenna from own runs
gnsslab live                                                # live with the HackRF
gnsslab live --file ~/gps_l1_60s.bin                        # replay a recording in real time
gnsslab guard ~/gps_live_20261209_182533.bin --save g.png   # check for jamming/spoofing
gnsslab record ~/glo_60s.bin --glonass --duration 60        # GLONASS band, 10 MS/s at 1601.72 MHz
gnsslab pos ~/glo_60s.bin --system glonass                  # GLONASS-only position

# Without hardware: generate and evaluate a synthetic recording
gnsslab synth test.bin --duration 1 --seed 1
gnsslab acq test.bin                      # compares automatically with test.bin.json

# Jamming and spoofing scenarios – only as files, never transmit
gnsslab synth jam.bin --locator JO31jf --fs 2M --duration 20 --jammer cw:25:200k:12
gnsslab synth spoof.bin --locator JO31jf --fs 2M --duration 20 --spoofer JO31nr:0:48:60
gnsslab guard spoof.bin --fs 2M
```

## EGNOS (SBAS)

GNSS-Lab receives the European SBAS EGNOS on L1 (`gnsslab sbas`, `pos --sbas`,
`live --sbas`, check box *EGNOS* in tab 6). It decodes these message types:

- **Corrections:** fast corrections (types 2–5) and long-term corrections
  (24/25) for GPS.
- **Ionosphere:** the grid (18/26), which replaces the Klobuchar model.
- **Integrity:** degradation (7/10) and service regions with δUDRE (27), used
  for horizontal and vertical protection levels (HPL/VPL, RTCA DO-229).
- **Time and orbits:** SBAS network time (12) and the GEO orbit (9).

What EGNOS sent in our recordings:

- S121 and S136 are operational. S148 sends test mode (type 0) only.
- Type 9 has URA 15, so EGNOS offers no ranging.
- Type 27 is one box from 20° to 72° N and 40° W to 40° E.
- The ionospheric grid needs 2–5 minutes after the start.

All message types, with fields, scale factors, observed values and how well
each is checked: **[docs/sbas_message_types.md](docs/sbas_message_types.md)**.
Algorithms and results: [docs/stage6_sbas.md](docs/stage6_sbas.md).

## Project structure

```
gnsslab/
  constants.py     GPS constants (IS-GPS-200)
  cacode.py        C/A code generator PRN 1–32
  iq.py            read/write IQ files (int8, uint8, int16, float32), level statistics
  signalgen.py     synthetic signal generator (Doppler, code Doppler, C/N0, ppm, navigation message,
                   jammers and time-limited signals – files only)
  acquisition.py   stage 1: PCPS acquisition, offset estimate, plausibility
  tracking.py      stage 2: DLL, FLL/PLL, bit sync, C/N0, lock, false-lock detector
  navigation.py    stage 3: subframes, parity, ephemerides, clock correction, encoder
  position.py      stage 4: orbits, pseudoranges, corrections, least squares, DOP, locator
  live.py          stage 5: ring buffer, sources, background search, cache, live receiver
  guard.py         stage 6A: checks against jamming and spoofing, search for double peaks
  estimation.py    stage 6C: Doppler velocity, Hatch carrier smoothing, Kalman filter
  galileo.py       stage 6B: Galileo E1 codes, BOC(1,1) replica, secondary code
  galtracking.py   stage 6B: Galileo tracking (pilot PLL, BOC DLL, secondary code sync)
  inav.py          stage 6B: Galileo I/NAV (Viterbi, deinterleaving, CRC-24Q, words, GST)
  beidou.py        stage 7: BeiDou B1C Weil codes, BOC(1,1) replica
  bdstracking.py   stage 7: B1C tracking (Galileo channel, 1800-chip secondary code)
  bdgim.py         stage 7: BeiDou global ionospheric model (BDGIM)
  almanac.py       stage 7: almanacs of GPS, Galileo and BeiDou, visibility prediction
  bcnav1.py        stage 7: B-CNAV1 (BCH, 64-ary LDPC, interleaver, CRC, ephemeris, BGTO)
  b1i.py           stage 7: BeiDou B1I Gold codes, Neumann-Hoffman code
  b1itracking.py   stage 7: B1I tracking (GPS channel, bit start from the NH pattern)
  d1nav.py         stage 7: BeiDou D1 (BCH(15,11), subframes, ephemeris, almanac, UTC)
  bands.py         frequency plans of all GNSS bands (record --band, bands) and their status
  glonass.py       stage 9: GLONASS L1OF channels (FDMA), 511-chip code, channel shift
  glotracking.py   stage 9: GLONASS tracking (GPS channel on the channel carrier, meander sync)
  gnav.py          stage 9: GLONASS strings (time marks, relative code, Hamming), ephemeris,
                   GLONASS time, Runge-Kutta orbit in PZ-90.02, encoder for tests
  l5.py            stage 10: GPS L5 codes (XA/XB), NH10/NH20, band constants
  l5tracking.py    stage 10: L5 tracking of I5 (GPS channel, symbol start from the NH10 pattern)
  cnav.py          stages 10, 15: CNAV of L5 and L2C (Viterbi, CRC-24Q, types 10/11/30), orbit, clock, encoder
  e5a.py           stage 10: Galileo E5a codes (14-stage registers), CS20/CS100 secondary codes
  e5atracking.py   stage 10: E5a tracking of E5a-I (symbol start from the CS20 pattern)
  fnav.py          stage 10: F/NAV pages (sync, interleaver, Viterbi, CRC), ephemeris, encoder
  b2a.py           stage 10: BeiDou B2a codes (13-stage Gold codes), 00010 and Weil secondary codes
  b2atracking.py   stage 10: B2a tracking of B2a_data (symbol start from the 00010 pattern)
  bcnav2.py        stage 10: B-CNAV2 frames (preamble, LDPC(96,48), CRC), message types, encoder
  l2c.py           stage 15: GPS L2C codes (CM, CL), search settings
  l2ctracking.py   stage 15: L2C tracking (data on CM, pilot CL)
  radar.py         radar view: deviation from an exact position, fading cloud
  geoid.py         height above sea level ↔ above the ellipsoid, worldwide (EGM96)
  adsb.py          stage 11: online ADS-B data of aircraft (NIC/NACp) as guard source
  forecast.py      sky forecast: satellites and PDOP of the next hours from the stored almanacs
  skyview.py       view of the own antenna, learned from its live runs
  gui_sky.py       user interface: tab 8, sky forecast
  satstatus.py     stage 12: satellite status from the signal and the operators (NAVCEN, GSC)
  wideband.py      stage 7: split a 20 MS/s wideband recording (file or live stream) into L1 and B1I
  spaceweather.py  stage 8: space weather files (NOAA SWPC, GFZ), scales, conditions
  ionomon.py       stage 8: S4, ΔTEC/ROTI from code minus carrier, B1C/B1I carrier pair
  nequick.py       Galileo ionosphere model NeQuick G (port of the EU JRC reference, EUPL v1.2)
  gaps.py          dropped samples (hackrf_transfer overruns) on L1, L2C, L5 band, E5b band, GLONASS: find, size, fill
  osnma.py         stage 6B: OSNMA – TESLA keys, tags, DSM-KROOT/PKR, ECDSA P-256
  sbas.py          stage 6D: EGNOS/SBAS – tracking (2 ms symbols), Viterbi, messages, corrections
  plots.py         plots for the command line (matplotlib)
  hackrf.py        recording through a RAM buffer (receive only, transmit options blocked)
  hackrflib.py     receives through libhackrf (receive functions only)
  hackrfreader.py  reads the HackRF in a process of its own (live, recordings, wideband)
  secondprocess.py live: receiver of the second HackRF in a process of its own (stage 16)
  priority.py      live: precedence over other programs for the receiving threads (macOS)
  cli.py           command line `gnsslab`
  gui.py           user interface (PySide6 + pyqtgraph)
  gui_live.py      user interface: live pages of tabs 2–5
  livedetail.py    details of the live receiver for these pages
  desktop.py       desktop icons for macOS, Linux, Windows
  resources/       app icon (PNG, ICO, ICNS), Galileo E1 code tables, BeiDou B1C code
                   parameters and LDPC matrices
install.sh / install.bat, start.sh / start.bat
tools/             helper scripts (icon, PDF manual: manual_screenshots.py, make_manual.py;
                   convert_sjtu_b1.py: public BeiDou GEO recording → B1I band file;
                   osnma_replay.py: check the OSNMA of a run again from --osnma-log;
                   convert_fgi_l5.py / convert_fgi_l1.py: public FGI spoofing recordings
                   → 13 MS/s L5 band file / 6.5 MS/s L1 file)
tests/             pytest tests (synthetic data)
docs/              documentation per stage, user manual (GNSS-Lab-Manual.pdf)
reference/         original script gps_acq.py (starting point)
```

## Tests

```bash
.venv/bin/pytest          # about 3 min, including a user interface smoke test (offscreen)
```

Among other things the tests check the first 10 chips of all 32 PRNs against
IS-GPS-200, the auto/cross-correlation properties of the Gold codes, level,
C/N0 and navigation bits of the generator, and detection, accuracy and absence
of false alarms of the acquisition (with and without TCXO, weak signals, code
Doppler, other sample rates). For the tracking, code and carrier errors, bit
boundary, error-free navigation bits and C/N0 are checked against the
generator's expected values (45 down to 31 dB-Hz). The navigation message is
checked with a real subframe as a test vector, with disturbed bit streams and
end to end, including the time mark against the generator. For the position
the generator creates orbit-consistent signals for a freely chosen receiver
location; the solution must hit this location within a few metres. The guard
is checked with synthetic jammers and spoofers (files only).

## Rebuilding the manual

The PDF is generated with Qt from `tools/make_manual.py`; the screenshots
come from the user interface running invisibly on a synthetic recording:

```bash
gnsslab synth demo.bin --locator JO31jf --duration 45 --count 8 --seed 2
.venv/bin/python tools/manual_screenshots.py demo.bin shots
.venv/bin/python tools/make_manual.py shots          # writes docs/GNSS-Lab-Manual.pdf
```

## Test status

Which band and signal was tested in which mode (file, live replay, live with
the HackRF, user interface), with real or only synthetic signals, and what is
still open: **[docs/status.md](docs/status.md)**.

## FAQ

Background questions – does a thunderstorm affect the signals, what do the
ionosphere and solar storms do, reception through a window, gain settings,
why BeiDou time is 14 s behind GPS, how accurate the position can be:
**[docs/faq.md](docs/faq.md)**.

## References

All standards, literature and software that GNSS-Lab is based on are listed
in **[docs/references.md](docs/references.md)**, with what each was used for.

## Inspiration

The 40C3 talk [“Bare-metal GPS: Hello, satellite! Learning signal processing
in Python, all the way down to the FPGA”](https://fahrplan.events.ccc.de/congress/2026/fahrplan/event/bare-metal-gps-hello-satellite-learning-signal-pro/)
by Milosch Meriac, given on 28 December 2026. GNSS-Lab was
inspired by the description of the talk announced beforehand.

## License

Copyright © Stefan Junger

GNSS-Lab is free software under the GNU General Public License, version 3
or (at your option) any later version (GPL-3.0-or-later). The full text is in
the file [LICENSE](LICENSE). The program comes without any warranty.
