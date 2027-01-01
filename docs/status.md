# Test status of all bands and modes

What was tested for each signal, in each mode, and with which signals. As
of 20 December 2026 (stage 15). Receive only: test signals are only ever
written to files, never transmitted.

**Modes:**

* **File:** the step-by-step commands `gnsslab acq / track / nav / pos` on a
  recording.
* **Live (replay):** `gnsslab live --file …`, a recording replayed through
  the live receiver.
* **Live (HackRF):** `gnsslab live` at the antenna, in real time.
* **GUI:** the step tabs 2–5 (recording and live page) and the live tab 6.

**Marks:**

* ✅ tested with real signals.
* 🧪 tested with synthetic signals only (`gnsslab synth`, automated tests).
* ⏳ not tested yet.
* – not available in this mode.

## Bands and signals

| Band (centre, rate) | Signal | File | Live (replay) | Live (HackRF) | GUI | Real signals: what was seen |
|---|---|---|---|---|---|---|
| L1 (1575.42 MHz, 4 MS/s) | GPS L1 C/A | ✅ | ✅ | ✅ | ✅ | many recordings and live runs at a window antenna; positions with 4–6 satellites |
| L1 | Galileo E1 (I/NAV) | ✅ | ✅ | ✅ | ✅ | ephemerides of all satellites within 60 s; joint GPS + Galileo position |
| L1 | Galileo OSNMA | ✅ | ✅ | ✅ | ✅ | offline: 12/12 TESLA keys, 13/13 tags correct. Live (2 × 60 min, 13 Dec 2026): root key signatures verified with public key 2 (incl. a root key change), 283/283 keys, 786 tags correct; the tags of E14 (out of service) never match its data – a note, no finding |
| L1 | BeiDou B1C (B-CNAV1) | ✅ | ✅ | ✅ | ✅ | 3 satellites, all frames without symbol errors, all CRCs valid |
| L1 | EGNOS (SBAS L1) | ✅ | ✅ | ✅ | ✅ | S121: 877 of 898 messages with valid CRC (15 min) |
| wide (1568.259 MHz, 20 MS/s) | BeiDou B1I D1 | ✅ | ✅ | ✅ | ✅ | live with GPS, Galileo, B1C and B1I: 10 satellites, PDOP 2.7 |
| wide | BeiDou B1I D2 (GEOs) | ✅ | 🧪 | ⏳ | 🧪 | beta. Real: one public 60-s recording from Shanghai (2017), all five GEOs decoded, B1I-only position 0.5–1.2 m from the published antenna position. Live test: Δt removes synthetic range errors; GUI tab *BeiDou D2 (beta)* |
| glonass (1601.71875 MHz, 10 MS/s) | GLONASS L1OF | ✅ (partly) | ✅ (partly) | ⏳ | ✅ (partly) | 3 satellites decoded without bit errors, ephemeris and almanac. A second recording at a window (17 Dec 2026, SPK6618H) again gave 3 satellites. No position yet: needs a fourth satellite |
| l5 (1176.45 MHz, 10/20 MS/s) | GPS L5 (CNAV) | ✅ | ✅ | ✅ | 🧪 | public FGI recording (Espoo, 2023): 6 satellites tracked 120 s; not in the position – flagged unhealthy (L5 not yet operational). Own recording at a window (17 Dec 2026, SPK6618H): 3 satellites, 32–46 dB-Hz, 93 s without loss, flagged unhealthy as well. Live (18 Dec 2026): G01, G08 tracked, CNAV ionosphere |
| l5 | Galileo E5a (F/NAV) | ✅ | ✅ | ✅ | ✅ | public FGI recording: 9 ephemerides in 120 s, position with B2a 0.1 m spread, PDOP 1.1. Own recording at a window (17 Dec 2026, SPK6618H): 4 satellites, 38–43 dB-Hz; position with 3 E5a and 4 B2a, residuals 0.8 m. Live with the HackRF (18 Dec 2026, 10 min): 3 E5a and 3–4 B2a, 362 positions, residuals 0.4 m, first position after 46 s. 28 Dec, 10 min: 544 positions, 1.3 m horizontally (median), height 2 m too low |
| l5 | BeiDou B2a (B-CNAV2) | ✅ | ✅ | ✅ | ✅ | public FGI recording: 9 ephemerides, BDGIM, GPS − UTC. Own recording at a window (17 Dec 2026, SPK6618H): 4 satellites, 33–38 dB-Hz, all in the position |
| e5b (1207.14 MHz, 10/20 MS/s) | Galileo E5b (I/NAV) | ✅ | 🧪 | ✅ | 🧪 | own recording at a window (19 Dec 2026, SPK6618H): 5 satellites, 30–40 dB-Hz, 4 ephemerides; position with 4 B2b, residuals 0.5 m. Live with the HackRF (10 min): 4 E5b and 3 B2b, 502 positions, no gap, first position after 98 s |
| e5b | BeiDou B2b (B-CNAV3) | ✅ | 🧪 | ✅ | 🧪 | same recording: 5 satellites, 32–44 dB-Hz, all 5 ephemerides and 98 % of the frames since weak ones are held (27 Dec 2026). Live (28 Dec): 4 satellites, the weakest at 29 dB-Hz held for 535 s |
| e5b | BeiDou PPP-B2b (GEOs) | 🧪 | 🧪 | 🧪 | – | stage 18: GEO codes, frames, message types 1–7, corrections applied in a position (`gnsslab pppb2b`, `pos --pppb2b`) – synthetic only: from here only C60 rises above the horizon (1.7°), none found in the real E5b recording |
| e5b | BeiDou B2I (D1, D2 beta) | 🧪 | 🧪 | ⏳ | 🧪 | none yet: three E5b recordings (19 Dec 2026 with C11 up, 1 Jan 2027 with C13 and C14, then C11 and C12 up) hold no B2I signal; compared with the ICD 2.0 (stage 22) |
| l2 (1227.60 MHz, 4 MS/s) | GPS L2C (CNAV) | ✅ (partly) | 🧪 | ✅ (partly) | 🧪 | own recording at a window (20 Dec 2026, SPK6618H): 3 satellites, 26–35 dB-Hz, all messages and ephemerides, ranges within 3 m. Live with the HackRF (10 min, 20 Dec): 4 satellites, 128 positions, PDOP 7, error about 23 m; second run (21 Dec): 7 satellites, PDOP 2.8, 544 positions from 56 s, 8.5 m horizontally (median) against the L5 band. Synthetic: 6 satellites, position within a few metres, a cut of 5.5 ms bridged in 1 s (stage 15) |
| g2 (1245.78 MHz, 10 MS/s) | GLONASS L2OF | ✅ | 🧪 | ✅ | 🧪 | own recording at a window (26 Dec 2026, SPK6618H): 4 satellites, 31–39 dB-Hz, position in all 120 epochs, 21 m horizontally from the reference at PDOP 12 (stage 21). Live with the HackRF (35 min, 28 Dec): 1340 positions with four satellites, 14 m horizontally (median), height 27 m too low |
| b3 (1268.52 MHz) | BeiDou B3I (D1, D2 beta) | ✅ | 🧪 | ✅ | 🧪 | own recording at a window (22 Dec 2026, SPK6618H): 4 satellites, 37–45 dB-Hz, 4 ephemerides, position in all 104 epochs, 11 m horizontally from the reference at PDOP 9.4 (stage 19). Live with the HackRF (10 min, 22 Dec): nothing dropped, 544 positions, first after 56 s, 24 m (median) at PDOP 14–52. User interface and D2 of the GEOs synthetic only |
| e6 (1278.75 MHz, 12 MS/s) | Galileo E6 (C/NAV, HAS) | 🧪 | 🧪 | 🧪 | – | stage 17: E6-B/C codes from the Technical Note, tracking on the E6-C pilot, C/NAV pages, HAS messages (Reed-Solomon, type 1) – checked against the example of the HAS ICD. Real (21 Dec 2026, SPK6618H, 120 s): 6 satellites, 714 C/NAV pages without CRC error, 15 HAS messages – clocks every 10 s, orbit and code biases of 49 GPS/Galileo satellites every 50 s; `gnsslab has`. Applying the corrections in a position: `gnsslab pos --has` (orbit, clock, code biases for GPS L1 C/A, Galileo E1/E5b), real check with two HackRFs (E6 + L1/E1 at the same time, indoors, five satellites): the position moves by under 1 m, the scatter stays (code noise dominates); gain not yet measurable without a surveyed point. Live: `gnsslab live --second-system e6`, 10-min run with two HackRFs, nothing dropped, 72 HAS messages applied to the L1/E1 position |

Live (HackRF) in the L5 band runs at 10 MS/s with a 9 MHz filter. That is
half the rate of the `record --band l5` plan and halves the tracking load. A
replay takes the rate from the recording's description, so 20 MS/s
recordings work too.

## Functions across the bands

| Function | Tested with | Notes |
|---|---|---|
| Position (Kalman filter, carrier smoothing, Doppler velocity) | ✅ | L1 systems and B1I; L5 band 🧪 |
| Two HackRFs, one position (stage 16) | ✅ / 🧪 | recordings and 2 × 10 min live with independent clocks (L2C + L1/E1), one run captured; 3 × 10 min live E5a/B2a + L1 (27 Dec 2026): in the last one B in all 567 positions, guard pairs of Galileo and BeiDou real; change of the GPS week corrected, not yet live; `--sync` (common clock) synthetic only; command line only |
| Guard (jamming, spoofing, plausibility) | ✅ / 🧪 | real: CW lines, sample gaps, clock jumps; a real spoofing attack from the public FGI-SpoofRepo (TG_SFMC): double peaks alarm, C/N0 suspicious, the 70 m position shift itself not reported. Own spoofers only synthetic (from files, never transmitted) |
| Space weather | ✅ | download of public indices, ΔTEC and ROTI from a 118 s recording |
| Ephemeris cache, almanac and search prediction | ✅ | GPS, Galileo, BeiDou, GLONASS |
| Sky forecast (`gnsslab sky`, tab 8) | ✅ | PDOP and elevations as in the position fix and the search prediction; agrees with the G2 live run of 26 Dec 2026 (the three satellites on the window side heard, one more there not). GPS satellites with L2C and L5 by block (the 15 used on L2C in stored live runs all belong to blocks that send it), B1C/B2a from BeiDou-3 only. View of the antenna learned from own runs: taught with 25 runs up to 22 Dec 2026 and tried on those of 25 to 27 Dec, 92 % of 324 cases right (satellite received or not), 89 % with an azimuth range set by hand, 46 % without either. Learning by itself after a live run: 🧪, not yet with a real run |
| Ionosphere: Klobuchar, NeQuick G, BDGIM | ✅ | BDGIM and NeQuick from L5-band messages 🧪 |
| Radar view (deviation from an exact position) | ✅ | |
| Aircraft as GNSS observers (online ADS-B, stage 11) | ✅ / 🧪 | query and assessment with real data of a test area (jamming suspicious); levels, spoofing patterns and the live hand-over with invented answers. Live with the HackRF at the antenna ⏳ |
| Satellite status, signal and operators (stage 12) | ✅ | both operator pages of 13 Dec 2026 read (NAVCEN 32 GPS, GSC 32 Galileo; E14 agrees with its signal); comparison, guard check and live hand-over with test pages. Live at the antenna with `--satstatus-online` on 17 Dec 2026: pages read, no disagreement |
| Fixed antenna and second band (stage 13) | ✅ / 🧪 | real FGI attack (TG_SFMC): both alarm 2 s after the takeover. The first live run (17 Dec 2026) showed false motion for 2091 of 3319 s; corrected, no finding with the positions of that run. The corrected check finds the FGI attack 3 s after the takeover. Live with the SPK6618H (18 Dec 2026, 2 × 60 min): no finding, except once 12 s after two data gaps – it now pauses after a gap. Second band live needs a second HackRF and a multi-band antenna |
| Gap search and repair (`gnsslab gaps`) | ✅ / 🧪 | GPS L1 (wideband recordings), L5 band (L5, E5a, B2a pilots) and GLONASS 🧪: the real gaps of 17 Dec 2026 found, filled copies track from start to end |
| LDPC decoding (B1C, B2a): belief propagation over GF(64) | 🧪 | about 8 dB better than the earlier flip search (simulation). Real B1C frames were already error-free before |
| Inter-system biases (Galileo, BeiDou, B1I, GLONASS, E5a, B2a) | ✅ / 🧪 | E5a–B2a with two real recordings (27 Dec 2026), live ⏳. With few satellites the EKF converges slowly (see stage 10) |

## Open

* **Own L5-band signals:** recorded (17 December 2026) and live with the
  HackRF (18 December 2026). GPS L5 in a position: not possible while
  the satellites flag their own L5 signal as unhealthy (not a fault of the receiver, see the
  [FAQ](faq.md#why-is-gps-l5-received-but-not-used-for-the-position)). 30-min live runs (18/19 December 2026): data gaps are now
  noticed with few weak satellites too (common code shift), and weak
  satellites are found again after a gap (up to four attempts). A run
  with 40 gaps had no wrong position. Since the HackRF is read by a process of
  its own: 30 and 60 min without any gap (before: 3–40 in 30 min; stage 10).
  Tracking on the pilots live (20 December 2026, 10 min): all satellites held,
  spread below 1 m, height as on L1. After a gap one time mark is enough for
  all satellites: position again after 7 s instead of 20–30 s (replayed
  recording; a real gap live has not occurred since).
  Open: the first position after 300 s and more with few satellites; the E5a–B2a
  bias settles slowly with few satellites of one system.
* **Cache emptied by macOS (fixed):** ephemerides, almanacs and the OSNMA
  files in `~/Library/Caches/GNSS-Lab` were gone on 18 December 2026, most
  likely removed by macOS while the disk was 94 % full. The files now live in
  `~/Library/Application Support/GNSS-Lab` (Linux `~/.local/share/gnsslab`),
  which is not cleared; the old folder is copied over once. The almanacs come
  back with the next L1 run (12.5 min for GPS).
* **Gaps without an overrun report:** hackrf_transfer reported none, yet the
  L5 recording of 17 December 2026 lacks 9.04 ms and the GLONASS recording
  1.07 and 5.83 ms (`gnsslab gaps` finds and fills them). Test recordings of
  18 December 2026: about one gap per minute at 20 MS/s, none at 10 MS/s; not
  the disk (a RAM buffer stayed empty), not the priority of hackrf_transfer;
  in the case checked they came with a burst of background work of macOS
  (stage 7, "Where the gaps come from"). The cause is open (the gaps of the
  L5 live runs had another one, see above); check every 20-MS/s recording with `gnsslab gaps`.
* **Gap search in more bands:** on L1 only GPS takes part (Galileo E1 and
  BeiDou B1C would help when few GPS satellites are visible); L2C has it (stage 15); new bands
  get it with their stage (G2 has it, stage 21). B2b shows a gap, but not its whole
  milliseconds; those come from the E5b pilot. B3I has it (stage 19), also
  without the whole milliseconds.
* **GLONASS:** a position from real signals needs a fourth visible
  satellite (recording outdoors). Live in real time with 8 or more channels
  is still to be tested.
* **BeiDou B1I D2:** checked with only one real recording (60 s, Shanghai). Whether D2 improves the position needs longer recordings; live with the HackRF needs a site in East Asia (beta).
* **Live data gaps:** 12 short gaps in the second 60-min run, 1 in the third
  (17 December 2026): its clock step of 1.76 ms raised no alarm, the C/N0 drop
  was explained by the gap. With the SPK6618H (18 December 2026) 3 and 6 gaps
  of 1.5–38.6 ms, 4 of them in the last 10 min of one run; all bridged, none
  reported by hackrf_transfer (see gaps without an overrun report).
* **Double peaks:** two alarms in the third run (G02, G26) without any other
  sign of spoofing, not explained yet. None in the two runs with the
  SPK6618H (18 December 2026).
* **L5 band:** GPS L5, E5a and B2a are followed on their pilots like E5b (20 December
  2026, checked with the recording and live for 10 minutes).
* **GPS L2C (stage 15):** recording and 10-min live run with real signals done
  (20 December 2026); second live run with 7 satellites and PDOP 2.8 (21 December
  2026): 8.5 m horizontally (median) against the L5 band, no gaps. Open: a real
  data gap live; the note about a satellite below the elevation mask has not
  appeared live yet (always 6 or more satellites); one "Doppler/orbit" finding of
  10 s (spread 50 Hz) without a slipping satellite, cause unknown. The message now
  names the satellite furthest off, so the next one can be traced (not yet live).
* **E5b band (stage 14):** recording and 10-min live run with real signals done
  (19 December 2026). First position now after 27 s (L5 band: 58 s).
  Weak B2b satellites (34 dB-Hz) now give nearly every
  frame (recording). E5b is now followed on its
  pilot and holds satellites down to about 26 dB-Hz (recording); live four
  satellites of 29–36 dB-Hz were held for 9 minutes. Open:
  weak B2b satellites are held since 27 December 2026 (live on 28 December: 29 dB-Hz for
  535 s), but one of them, high above the building, was 4 to 10 m off; the height was 10 m too low.
* **GLONASS G2 (stage 21):** recording with real signals (26 December 2026) and live
  position (28 December) done; satellites of 28 to 30 dB-Hz are held since then, not yet seen live.
* **BeiDou B2I (stage 22):** built, synthetic only. Three real recordings searched, no
  B2I in them. Compared with the ICD 2.0. The almanac (received on B3I, 1 January 2027) reports B2I as normal only for C09 and C10, not received so far. Open: a recording and a live run outdoors with a free view.
* **Height:** 2 to 7 m too low on average on all bands; by the height measured on
  28 December even 4 to 9 m; the same on all bands and for strong signals; the
  reference height is confirmed (28 December), a run outdoors is to tell building and program apart (stage 16, "All bands compared").
* **Second HackRF (stage 16):** two bands at the same time, one position; the
  second stream is tied to the first by the signals (21 December 2026: recordings
  1.2 m instead of 14 m; two live runs of 10 min, the second captured: PDOP
  21 → 2.7, 95 % of the errors 30 m → 15 m; tie over 60 s and a remaining offset
  per epoch, after a crystal still warming up made the first run drift). Open:
  a surveyed reference (the median of about 8 m is common to all signals); the
  ionosphere-free combination (`--iono-free`) is built but at the window site worse
  (30 m instead of 7 m: the unmodelled ionosphere of 1–6 m is smaller than the
  tripled noise) – to be tried outdoors or in a storm; the guard check of the same
  satellite on two bands (`band_pair`) is built, measured on the capture (range
  within 17 m, range rate within 5 m/s) and found a synthetic L1 spoofer 100 m
  away – not yet run live; the user interface has it since 21 December 2026 (tab
  Live, replay of the capture checked, not yet with the HackRFs); `--sync` with a
  real clock cable (only synthetic so far).
* **Own reception of aircraft (stage 20):** built and checked with synthetic
  signals, also the hand-over to the guard during a live run; open: the first
  reception with a HackRF and a live run with GNSS and aircraft together.
