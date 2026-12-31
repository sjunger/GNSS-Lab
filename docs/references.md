# References

Sources that GNSS-Lab is based on or was checked against, grouped by kind.
For each source the list says what it was used for and where. New sources are
added here when they are used.

## Interface specifications and standards

| Source | Used for | Where |
|---|---|---|
| **IS-GPS-200**, Navstar GPS Space Segment / Navigation User Interfaces | C/A codes (G1/G2 taps), LNAV message (subframes, parity, TOW, week), ephemeris and clock model (table 20-IV), almanac (table 20-VI), Klobuchar ionosphere model (20.3.3.5.2.5), UTC parameters; L2C: CM/CL codes (3.2.1.4, 3.2.1.5, table 3-IIa), CNAV at 25 bit/s | `cacode.py`, `navigation.py`, `position.py`, `almanac.py`; [stage 1](stage1_acquisition.md), [3](stage3_navigation.md), [4](stage4_position.md), [15](stage15_l2c.md) |
| **Galileo OS SIS ICD**, European GNSS (Galileo) Open Service Signal-In-Space Interface Control Document | E1-B/C memory codes (annex C), BOC(1,1), I/NAV pages, field layout and scale factors (section 4.3), convolutional code, interleaver, CRC-24Q, almanac (words 7–10), GST−GPS offset (GGTO) | `galileo.py`, `inav.py`, `almanac.py`; [stage 6B](stage6_galileo.md) |
| **Galileo OS SIS ICD, issue 2.1**, November 2023, [gsc-europa.eu](https://www.gsc-europa.eu/electronic-library/programme-reference-documents) | E5a-I/Q primary codes (tables 15–17), secondary codes CS20 and CS100n (tables 20–22), F/NAV page and frame layout (tables 26–34), FEC example (annex D.1), single-frequency BGD correction (equation 18) | `e5a.py`, `e5atracking.py`, `fnav.py`; [stage 10](stage10_l5.md) |
| **Galileo OS SIS ICD, issue 2.3**, December 2026, [gsc-europa.eu](https://www.gsc-europa.eu/electronic-library/programme-reference-documents) | E5b-I/Q primary codes (tables 16, 19, 20), secondary codes CS4 and CS100, I/NAV on E5b-I (page timing, reserved fields), BGD(E1,E5b) | `e5b.py`, `inav.py`; [stage 14](stage14_e5b.md) |
| **BDS-SIS-ICD-PPP-B2b-1.0**, BeiDou Navigation Satellite System Signal In Space Interface Control Document, Precise Point Positioning Service Signal PPP-B2b (Version 1.0), China Satellite Navigation Office, July 2020, [en.beidou.gov.cn](http://en.beidou.gov.cn/SYSTEMS/ICD/) | GEO codes (table 5-1), frame and LDPC matrix (6.1, identical to B-CNAV3), message types 1–7 and 63 (6.2), issue numbers and validity (6.2.1.2, 6.3), user algorithms (7.3–7.5) | `b2b.py`, `pppb2b.py`; [stage 18](stage18_pppb2b.md) |
| **BDS-SIS-ICD-B3I-1.0**, BeiDou Navigation Satellite System Signal In Space Interface Control Document, Open Service Signal B3I (Version 1.0), China Satellite Navigation Office, February 2018, [en.beidou.gov.cn](http://en.beidou.gov.cn/SYSTEMS/ICD/) | signal (4.2), codes and G2 phases (4.3, table 4-1), group delay reference (4.2.10), D1/D2 messages (5) | `b3i.py`, `b3itracking.py`; [stage 19](stage19_b3i.md) |
| **Galileo E6-B/C Codes Technical Note**, issue 1, January 2019, European Union, [gsc-europa.eu](https://www.gsc-europa.eu/) | E6-B and E6-C primary codes (annex A.3/A.4), E6-C secondary codes CS100n (table 2), assignment to the satellites (2.5); the codes are reproduced unchanged under the EU's Authorisation (annex B) | `e6codes.py`, `e6.py`; [stage 17](stage17_e6.md) |
| **Galileo HAS SIS ICD**, issue 1.0, May 2022, European Union, [gsc-europa.eu](https://www.gsc-europa.eu/) | C/NAV page on E6-B (sync, coding, interleaving, CRC), HAS page header, message type 1 (mask, orbit, clock, biases), Reed-Solomon RS(255,32), time of application; example of annex C as test | `has.py`, `tests/test_e6.py`; [stage 17](stage17_e6.md) |
| **GLONASS ICD L1, L2, Edition 5.1**, Global Navigation Satellite System GLONASS Interface Control Document, Navigational radiosignal in bands L1, L2, Russian Institute of Space Device Engineering, Moscow 2008 (two mirrored copies compared, byte-identical) | L1OF and L2OF carriers and channels, L1–L2 delay Δτn, PR code generator (fig. 3.3), meander, time mark, relative code, string/frame/superframe structure, Hamming code (4.7), immediate data and almanac fields with scale factors (tables 4.5–4.11), GLONASS time and UTC(SU), PZ-90.02 constants, orbit integration (appendix A.3.1), NT/N4 date (A.3.1.3) | `glonass.py`, `glotracking.py`, `gnav.py`, `g2.py`; [stage 9](stage9_glonass.md), [stage 21](stage21_g2.md) |
| **IS-GPS-705J**, Navstar GPS Space Segment / User Segment L5 Interfaces, 1 August 2022, [navcen.uscg.gov](https://www.navcen.uscg.gov/gps-technical-references) | L5 code generator (XA/XB, figure 3-2), code phase assignments (tables 3-Ia/3-Ib), NH10/NH20, convolutional code and timing (3.3.3), CNAV message structure, types 10/11/30 with scale factors (tables 20-I to 20-IV), orbit equations (table 20-II), L5 clock correction with T_GD and ISC | `l5.py`, `l5tracking.py`, `cnav.py`; [stage 10](stage10_l5.md) |
| **BDS-SIS-ICD-B1C-1.0**, BeiDou Navigation Satellite System Signal In Space Interface Control Document, Open Service Signal B1C, China Satellite Navigation Office, December 2017, [en.beidou.gov.cn](http://en.beidou.gov.cn/SYSTEMS/ICD/) | Weil code parameters (tables 5-2 to 5-4), B1C signal structure and power shares, B-CNAV1 frame, BCH codes, LDPC parity-check matrices and encoding examples (annex), interleaver, CRC-24Q, field layouts and scale factors, ephemeris and clock algorithms, BGTO, subframe 3 pages (BDGIM with its tables of predicted coefficients, UTC, EOP, reduced and midi almanacs) | `beidou.py`, `bdstracking.py`, `bcnav1.py`, `bdgim.py`; [stage 7](stage7_beidou.md) |
| **BDS-SIS-ICD-2.0**, BeiDou Navigation Satellite System Signal In Space Interface Control Document, Open Service Signal (Version 2.0), China Satellite Navigation Office, December 2013, copy of the [University of New Brunswick](https://gge.ext.unb.ca/Resources/beidou_icd_english_ver2.0.pdf) | B2I: carrier, code generator and phase table common with B1I, T_GD2, ionospheric factor, health bit | `b2i.py`, `b2itracking.py`; [stage 22](stage22_b2i.md) |
| **BDS-SIS-ICD-B1I-3.0**, BeiDou Navigation Satellite System Signal In Space Interface Control Document, Open Service Signal B1I, China Satellite Navigation Office, February 2019, [en.beidou.gov.cn](http://en.beidou.gov.cn/SYSTEMS/ICD/) | B1I carrier and chip rate, G1/G2 registers and phase taps (table 4-1), Neumann-Hoffman code, D1/D2 structure, BCH(15,11) and interleaving, subframe and page layouts with scale factors (ephemeris, clock, Klobuchar, almanac, health, BDT–UTC), GEO orbit rotation; D2 frame structure, subframes 1–5 (figures 5-14 to 5-18), Δt, UDREI, RURAI, ionospheric grid and its interpolation (tables 5-22 to 5-28) | `b1i.py`, `b1itracking.py`, `d1nav.py`, `d2nav.py`; [stage 7](stage7_beidou.md) |
| **BDS-SIS-ICD-B2a-1.0**, BeiDou Navigation Satellite System Signal In Space Interface Control Document, Open Service Signal B2a, China Satellite Navigation Office, December 2017, [en.beidou.gov.cn](http://en.beidou.gov.cn/SYSTEMS/ICD/) | B2a data/pilot primary codes (tables 5-2, 5-3), secondary codes (table 5-4), B-CNAV2 frame, CRC-24Q and LDPC(96,48) with encoding example (section 6, annex), message types 10–40, group delays (equation 7-5) | `b2a.py`, `b2atracking.py`, `bcnav2.py`; [stage 10](stage10_l5.md) |
| **BDS-SIS-ICD-B2b-1.0**, BeiDou Navigation Satellite System Signal In Space Interface Control Document, Open Service Signal B2b, China Satellite Navigation Office, July 2020, [en.beidou.gov.cn](http://en.beidou.gov.cn/SYSTEMS/ICD/) | B2b_I codes (table 5-1), B-CNAV3 frame, LDPC(162,81) matrix and encoding example, message types 10/30/40, clock correction (equation 7-4) | `b2b.py`, `bcnav3.py`; [stage 14](stage14_e5b.md) |
| **CODE global ionosphere maps** (IONEX), Center for Orbit Determination in Europe, Astronomical Institute, University of Bern, [aiub.unibe.ch](https://www.aiub.unibe.ch/research/code___analysis_center/) – IONEX format: S. Schaer et al., *IONEX: The IONosphere Map EXchange Format Version 1*, 1998 | independent vertical TEC for the comparison with BDGIM, Klobuchar and NeQuick G | `tools/iono_vs_ionex.py`, `tools/bdgim_vs_ionex.py`; [stage 7](stage7_beidou.md) |
| **IGS broadcast navigation files** (RINEX 3), BKG GNSS data centre, [igs.bkg.bund.de](https://igs.bkg.bund.de/) – header `IONOSPHERIC CORR` | check of the received GPS α/β and Galileo ai0–ai2 for the map comparison | [stage 7](stage7_beidou.md) |
| **NOAA Space Weather Prediction Center** (SWPC), data services [services.swpc.noaa.gov](https://services.swpc.noaa.gov/) and the NOAA space weather scales [swpc.noaa.gov/noaa-scales-explanation](https://www.swpc.noaa.gov/noaa-scales-explanation) | planetary Kp, solar wind (DSCOVR/ACE), GOES X-ray flux, F10.7; G and R scales | `spaceweather.py`; [stage 8](stage8_spaceweather.md) |
| **GFZ Potsdam**, Geomagnetic Kp index, J. Matzka et al., *The geomagnetic Kp index and derived indices of geomagnetic activity*, Space Weather 19, 2021, [kp.gfz-potsdam.de](https://kp.gfz-potsdam.de/) | definitive Kp (text file format) | `spaceweather.py`; [stage 8](stage8_spaceweather.md) |
| European Commission, *European GNSS (Galileo) Open Service – Ionospheric Correction Algorithm for Galileo Single Frequency Users*, issue 1.2, September 2016 | NeQuick G: Az, MODIP, CCIR maps, profile, slant TEC integration | `nequick.py`; [stage 6B](stage6_galileo.md) |
| Joint Research Centre, *NeQuickG JRC* reference implementation, © European Union 2019, EUPL v1.2 (github.com/odrisci/NeQuickJRC) | ported to Python; MODIP grid, CCIR files and benchmark taken unchanged | `nequick.py`, `data/nequick`, `tests/data/benchmark*` |
| X. Pi, A. J. Mannucci, U. J. Lindqwister, C. M. Ho, *Monitoring of global ionospheric irregularities using the worldwide GPS network*, Geophysical Research Letters 24 (18), 1997 | rate of TEC (ROT) and its index ROTI | `ionomon.py`; [stage 8](stage8_spaceweather.md) |
| A. J. Van Dierendonck, J. Klobuchar, Q. Hua, *Ionospheric scintillation monitoring using commercial single frequency C/A code receivers*, Proc. ION GPS-93, 1993 | S4 from the correlator intensity, detrending and noise-floor correction (GNSS-Lab derives the floor for its own 1-ms non-coherent averaging) | `ionomon.py`; [stage 8](stage8_spaceweather.md) |
| **Galileo OSNMA SIS ICD**, issue 1.1 | OSNMA field layout, MAC look-up table (annex C), TESLA key chain, DSM-KROOT / DSM-PKR | `osnma.py`; [stage 6B](stage6_galileo.md) |
| **Galileo OSNMA Receiver Guidelines**, issue 1.3 | Verification steps; test vectors of annex A are in the unit tests | `osnma.py`, `tests/test_osnma.py` |
| **RTCA DO-229** (MOPS for GPS/SBAS airborne equipment), appendices A and J | SBAS messages, corrections, degradation (ε_fc, ε_rrc, ε_ltc, ε_er, ε_iono), protection levels, ionospheric grid interpolation, type 27 regions | `sbas.py`; [stage 6D](stage6_sbas.md), [message types](sbas_message_types.md). The document itself was **not available**: field layouts come from the sources below and were checked against real data. |
| **EGM96** geoid, National Geospatial-Intelligence Agency (NGA), public domain; grid `us_nga_egm96_15.tif` of the PROJ data collection ([cdn.proj.org](https://cdn.proj.org)) | height above sea level ↔ above the ellipsoid | `geoid.py`, `data/geoid`; [stage 4](stage4_position.md) |
| **WGS 84** | Earth model (ellipsoid, Earth rotation rate, GM) | `navigation.py`, `position.py` |

## Literature and web pages

| Source | Used for |
|---|---|
| T. Walter, *Satellite Based Augmentation Systems*, book chapter 14, Stanford GPS Laboratory, [PDF](https://web.stanford.edu/group/scpnt/gpslab/pubs/books/Chapter14SBAS.pdf) | EGNOS GEO satellites without ranging; EGNOS type 27 as a box around Europe |
| Navipedia (ESA), [The EGNOS SBAS Message Format Explained](https://gssc.esa.int/navipedia/index.php/The_EGNOS_SBAS_Message_Format_Explained) | Purpose of the SBAS message types, type 12 structure (UTC parameters in GPS format, then GPS time), type 27 rules (IODS, priority, time-out 86 400 s) |
| NovAtel OEM7 documentation, [SBAS27 log](https://docs.novatel.com/OEM7/Content/Logs/SBAS27.htm) | Type 27 fields per region (two coordinates, shape 0 = triangle, 1 = square) |
| J. Sanz, J. M. Juan (gAGE/UPC), lecture slides *Augmentation Systems*, [PDF](https://server.gage.upc.edu/TEACHING_MATERIAL/GMB2022/SLIDES/L12.Augmentation_Systems.pdf) | Check of the degradation model: σ_flt, ε_fc, ε_rrc, ε_ltc, ε_er; message time-outs; fast correction time-outs from type 7 between 12 and 120 s |
| ICAO, [SBAS Authentication SARPs (draft)](https://www.icao.int/sites/default/files/airnavigation/CNS/Draft-SARPs.pdf) | Official ICAO draft amendment of Annex 10 App. B. Meaning of I_fc (table B-92 note 4: precision approach time-out, broadcast interval I_fc/2); data time-outs (table B-94). No field details for types 12 and 27, no type 27 region geometry, no rows of table B-95 |
| R. Hatch, *The synergism of GPS code and carrier measurements*, 3rd International Geodetic Symposium on Satellite Doppler Positioning, 1982 | Carrier smoothing of the pseudoranges (Hatch filter), [stage 6C](stage6_accuracy.md) |
| Maidenhead locator system (IARU) | Locator from position and back, plausibility check |
| PocketSDR (T. Takasu) and GNSS-SDR (CTTC), open source receivers | Initial register states of the L2 CM and CL codes of PRN 1–32 (IS-GPS-200, table 3-IIa), compared with each other for CM; `l2c.py`, [stage 15](stage15_l2c.md) |
| GNSS-SDR (CTTC), `Galileo_E6.h` | The 100 E6-B/C primary codes, compared character by character with those read from the Technical Note: identical | `e6codes.py`, [stage 17](stage17_e6.md) |

## Online data

| Source | Used for |
|---|---|
| [adsb.lol](https://adsb.lol), API `https://api.adsb.lol/v2/point/…` (data under ODbL 1.0) | Stage 11: ADS-B aircraft data of a region with NIC, NACp, SIL and lost-GNSS markers. Default source. |
| [adsb.fi](https://adsb.fi) open data, `https://opendata.adsb.fi/api/v3/lat/…/lon/…/dist/…` (personal non-commercial use) | Stage 11: alternative source in the same format. |
| readsb, [README-json.md](https://github.com/wiedehopf/readsb/blob/dev/README-json.md) (wiedehopf) | Meaning of the fields `nic`, `nac_p`, `sil`, `rc`, `type`, `gpsOkBefore`, `seen_pos` in the answers. Read only. |
| [gpsjam.org](https://gpsjam.org) (J. Wiseman) | Idea: share of aircraft with degraded navigation accuracy as a map of GNSS interference. |
| US Coast Guard Navigation Center (NAVCEN), [GPS constellation status](https://www.navcen.uscg.gov/gps-constellation) | Stage 12: latest NANU per GPS satellite (type, subject with outage window) |
| European GNSS Service Centre (GSC), [constellation information](https://www.gsc-europa.eu/system-service-status/constellation-information) | Stage 12: status and active NAGU per Galileo satellite |
| NOAA Space Weather Prediction Center | Stage 8: space weather indices (see stage 8). |

## Recordings of others

| Source | Used for |
|---|---|
| ION GNSS SDR Metadata Standard, [sample data](https://sdr.ion.org/api-sample-data.html), data set "SJTU" (Shanghai Jiao Tong University), `SJTU_Beidou2-B1.dat` (750 MB, 60 s, 28 August 2017) | The only real BeiDou GEO signals available to GNSS-Lab: check of the D2 decoder (beta) and the D2 corrections. Downloaded, read only, not part of the repository; converted with `tools/convert_sjtu_b1.py`. Results in `docs/stage7_beidou.md`. |
| Finnish Geospatial Research Institute (FGI), FGI-SpoofRepo, [Fairdata](https://etsin.fairdata.fi/dataset/367379a8-7d78-4b08-91f0-8027ce7a621b) (CC BY 4.0), scenario TG_SFMC, `TGS_L5_E5a.dat` (20.2 GB, 389 s, 26 MS/s, 3 October 2023) | Stage 10 with real signals: GPS L5, Galileo E5a, BeiDou B2a; found the mirrored spectrum of the front-end |
| FGI-SpoofRepo, scenario TG_SFMC, `TGS_L1_E1.dat` (10.1 GB, 389 s, real 8-bit samples at 26 MS/s on 1569.03 MHz) | Real spoofing attack on GPS L1 and Galileo E1, with the genuine L5 band as truth (`docs/stage6_guard.md`); converted with `tools/convert_fgi_l1.py` |

## Software

| Source | Used for |
|---|---|
| [RTKLIB](https://github.com/tomojitakasu/RTKLIB), T. Takasu, `src/sbas.c` (BSD-2-Clause) | IGP band tables of the ionospheric grid; field layout of SBAS type 9. Read only, not run. Credited in `sbas.py`. |
| [Wireshark](https://gitlab.com/wireshark/wireshark), SBAS L1 dissector `epan/dissectors/packet-sbas_l1.c` (GPL-2.0-or-later) | Check of field layouts and tables (it cites ICAO Annex 10, Appendix B): type 7 factors a (table B-72), δUDRE (table B-74), type 27 shape bit, type 12 layout, type 10 fields. Read only. |
| [HackRF](https://github.com/greatscottgadgets/hackrf) tools (`hackrf_transfer`, `hackrf_info`) | Recording, only in receive mode (`-r`) |
| NumPy, SciPy, PySide6, pyqtgraph, matplotlib | Signal processing, user interface, plots |

## Inspiration

- Milosch Meriac, [“Bare-metal GPS: Hello, satellite! Learning signal
  processing in Python, all the way down to the FPGA”](https://fahrplan.events.ccc.de/congress/2026/fahrplan/event/bare-metal-gps-hello-satellite-learning-signal-pro/),
  40C3 talk, given on 28 December 2026 (GNSS-Lab started from its announced description).

## Own measurements

Recordings with a HackRF One (PortaPack H2, TCXO) and an active GNSS antenna at
a window in JO31jf (see the README, section *Hardware*):

- 10 and 11 December 2026: EGNOS, four recordings of 6–15 minutes
- earlier recordings for GPS, Galileo and live operation (see the stage
  documents)

The results are in the stage documents. The recordings themselves are not
part of the repository.
