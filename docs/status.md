# Test status of all bands and modes

What was tested for each signal, in each mode, and with which signals. As
of 17 December 2026 (stage 13). Receive only: test signals are only ever
written to files, never transmitted.

**Modes:**

* **File:** the step-by-step commands `gnsslab acq / track / nav / pos` on a
  recording.
* **Live (replay):** `gnsslab live --file …`, a recording replayed through
  the live receiver.
* **Live (HackRF):** `gnsslab live` at the antenna, in real time.
* **GUI:** the step tabs 2–5 and the live tab 6.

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
| l5 | Galileo E5a (F/NAV) | ✅ | ✅ | ✅ | ✅ | public FGI recording: 9 ephemerides in 120 s, position with B2a 0.1 m spread, PDOP 1.1. Own recording at a window (17 Dec 2026, SPK6618H): 4 satellites, 38–43 dB-Hz; position with 3 E5a and 4 B2a, residuals 0.8 m. Live with the HackRF (18 Dec 2026, 10 min): 3 E5a and 3–4 B2a, 362 positions, residuals 0.4 m, first position after 46 s |
| l5 | BeiDou B2a (B-CNAV2) | ✅ | ✅ | ✅ | ✅ | public FGI recording: 9 ephemerides, BDGIM, GPS − UTC. Own recording at a window (17 Dec 2026, SPK6618H): 4 satellites, 33–38 dB-Hz, all in the position |
| e5b (1207.14 MHz) | Galileo E5b, BeiDou B2b, B2I | – | – | – | – | band plan only (`gnsslab bands`, `record --band e5b`) |
| l2 (1227.60 MHz) | GPS L2C | – | – | – | – | band plan only |
| g2 (1245.78 MHz) | GLONASS L2OF | – | – | – | – | band plan only |
| b3 (1268.52 MHz) | BeiDou B3I | – | – | – | – | band plan only |
| e6 (1278.75 MHz) | Galileo E6 (HAS) | – | – | – | – | band plan only |

Live (HackRF) in the L5 band runs at 10 MS/s with a 9 MHz filter. That is
half the rate of the `record --band l5` plan and halves the tracking load. A
replay takes the rate from the recording's description, so 20 MS/s
recordings work too.

## Functions across the bands

| Function | Tested with | Notes |
|---|---|---|
| Position (Kalman filter, carrier smoothing, Doppler velocity) | ✅ | L1 systems and B1I; L5 band 🧪 |
| Guard (jamming, spoofing, plausibility) | ✅ / 🧪 | real: CW lines, sample gaps, clock jumps; a real spoofing attack from the public FGI-SpoofRepo (TG_SFMC): double peaks alarm, C/N0 suspicious, the 70 m position shift itself not reported. Own spoofers only synthetic (from files, never transmitted) |
| Space weather | ✅ | download of public indices, ΔTEC and ROTI from a 118 s recording |
| Ephemeris cache, almanac and search prediction | ✅ | GPS, Galileo, BeiDou, GLONASS |
| Ionosphere: Klobuchar, NeQuick G, BDGIM | ✅ | BDGIM and NeQuick from L5-band messages 🧪 |
| Radar view (deviation from an exact position) | ✅ | |
| Aircraft as GNSS observers (online ADS-B, stage 11) | ✅ / 🧪 | query and assessment with real data of a test area (jamming suspicious); levels, spoofing patterns and the live hand-over with invented answers. Live with the HackRF at the antenna ⏳ |
| Satellite status, signal and operators (stage 12) | ✅ | both operator pages of 13 Dec 2026 read (NAVCEN 32 GPS, GSC 32 Galileo; E14 agrees with its signal); comparison, guard check and live hand-over with test pages. Live at the antenna with `--satstatus-online` on 17 Dec 2026: pages read, no disagreement |
| Fixed antenna and second band (stage 13) | ✅ / 🧪 | real FGI attack (TG_SFMC): both alarm 2 s after the takeover. The first live run (17 Dec 2026) showed false motion for 2091 of 3319 s; corrected, no finding with the positions of that run. The corrected check finds the FGI attack 3 s after the takeover. Live with the SPK6618H (18 Dec 2026, 2 × 60 min): no finding, except once 12 s after two data gaps – it now pauses after a gap. Second band live needs a second HackRF and a multi-band antenna |
| Gap search and repair (`gnsslab gaps`) | ✅ / 🧪 | GPS L1 (wideband recordings), L5 band (L5, E5a, B2a pilots) and GLONASS 🧪: the real gaps of 17 Dec 2026 found, filled copies track from start to end |
| LDPC decoding (B1C, B2a): belief propagation over GF(64) | 🧪 | about 8 dB better than the earlier flip search (simulation). Real B1C frames were already error-free before |
| Inter-system biases (Galileo, BeiDou, B1I, GLONASS, E5a, B2a) | ✅ / 🧪 | E5a and B2a 🧪. With few satellites the EKF converges slowly (see stage 10) |

## Open

* **Own L5-band signals:** recorded (17 December 2026) and live with the
  HackRF (18 December 2026). GPS L5 in a position: the satellites flag L5
  unhealthy. 30-min live runs (18/19 December 2026): data gaps are now
  noticed with few weak satellites too (common code shift), and weak
  satellites are found again after a gap (up to four attempts). A run
  with 40 gaps had no wrong position. Since the
  HackRF is read by a process of its own: one 30-min run without any gap
  (before: 3–40 per run; stage 10). Open: confirm this with further runs; the
  first position after 300 s and more with few satellites; 20–30 s without a
  position after a gap until the next time marks.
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
  BeiDou B1C would help when few GPS satellites are visible); new bands
  (L2C, E5b/B2b, G2, B3I, E6) get it with their stage.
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
* **Other bands** (live from the start like the L5 band: reading process, gap
  detection by common code shift): GPS L2C, Galileo E5b/E6, BeiDou B2b/B3I, GLONASS G2 –
  band plans only, processing is a future stage.
* **Second HackRF:** two bands at the same time, e.g. L1 and L5 for
  ionosphere-free dual-frequency positions. Hardware on hand, not yet used.
* **Own ADS-B reception (wish list):** decode 1090 MHz with the HackRF as a
  local jamming/spoofing indicator next to the online aircraft data. All
  hardware is on hand: a second HackRF, a SAWbird+ ADS-B filter/LNA and a
  1090 MHz antenna.
