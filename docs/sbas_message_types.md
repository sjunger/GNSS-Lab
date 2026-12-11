# SBAS message types – reference

This page collects what GNSS-Lab knows about each SBAS (EGNOS) message type:
the fields, how they are used, what EGNOS actually sent in our recordings, and
how well each part is checked. The theory and the algorithms are in
[stage6_sbas.md](stage6_sbas.md). Code: `gnsslab/sbas.py`.

## Frame

Every second each SBAS satellite sends one message of 250 bits:

| Bits | Content |
|---|---|
| 0–7 | preamble, rotating 0x53, 0x9A, 0xC6 |
| 8–13 | message type 0–63 |
| 14–225 | 212 data bits |
| 226–249 | CRC-24Q (as Galileo I/NAV) |

The bit offsets below count from the first data bit (bit 14 of the message).
"s" after a bit count means signed (two's complement).

## Overview

Intervals per SBAS satellite, counted in a 10-minute recording.

| Type | Name | Used for | EGNOS sends (11 Dec 2026) | Status |
|---|---|---|---|---|
| 0 | do not use (test) | corrections of this satellite not used for 60 s | S148 only, continuously | ✓ real data |
| 1 | PRN mask | order of the corrections | every ~75 s, GPS 1–32 + S121, S136 | ✓ real data |
| 2–5 | fast corrections | PRC added to the pseudorange; UDREI | 2, 3, 4 every ~4 s | ✓ real data |
| 7 | fast correction degradation | ε_fc, time-outs, ε_rrc | every ~75 s, t_lat 3 s, AI 15 | ✓ real data |
| 9 | GEO navigation | SBAS satellite as ranging source | every ~75 s, URA 15 | ✓ decoded; ranging not usable (URA 15) |
| 10 | degradation parameters | ε_ltc, ε_er, ε_iono, ε_rrc, RSS flags | every ~75 s | ✓ real data |
| 12 | SBAS network time / UTC | SNT − GPS for the GEO clock; report | every ~3–4 min | ✓ real data |
| 17 | GEO almanacs | – (counted) | every ~3–4 min | – |
| 18 | ionospheric grid mask | which grid points type 26 refers to | every ~40 s, bands 3, 4, 5, 6, 9 | ✓ real data |
| 24 | mixed fast / long-term | long-term half used | not sent | tests only |
| 25 | long-term corrections | satellite position and clock | every ~18 s | ✓ real data (IODEs match) |
| 26 | ionospheric delays | slant delay instead of Klobuchar; σ_GIVE | every ~10 s | ✓ real data |
| 27 | service message | δUDRE at the user position | every ~3–4 min, one box over Europe | ✓ real data; layout and tables match Wireshark; triangle corners not in any free source (conservative) |
| 28 | clock/ephemeris covariance | – | not sent (excludes 27) | – |
| 63 | null message | – | – | – |

## Type 0 – do not use

The satellite is in test mode. GNSS-Lab ignores the corrections of *that*
satellite for 60 s after each type 0; `--sbas-test` uses them anyway. EGNOS
sends type 0 continuously on S148 (test satellite); S121 and S136 never did.

## Type 1 – PRN mask

| Bits | Field |
|---|---|
| 0–209 | one bit per PRN slot 1–210 (1–37 GPS, 120–158 SBAS, …) |
| 210–211 | IODP |

The corrections of types 2–5, 7, 24 and 25 refer to mask positions, not to
PRNs; they only count if their IODP matches the mask. Seen: GPS 1–32, S121
and S136.

## Types 2–5 – fast corrections

| Bits | Field | Scale |
|---|---|---|
| 0–1 | IODF | |
| 2–3 | IODP | |
| 4–159 | 13 × PRC, 12 bits s | 0.125 m |
| 160–211 | 13 × UDREI, 4 bits | |

Type 2 covers mask positions 1–13, type 3 14–26, and so on. UDREI 14 = not
monitored, 15 = do not use; otherwise σ²_UDRE from a table (0.052 … 2078 m²).

- **Use:** PRC is added to the pseudorange. The time-out is 1.5·I_fc (I_fc
  from type 7, 18 s for EGNOS; without type 7: 18 s).
- **Seen:** corrections between −1.9 and +1.8 m. They change only in steps of
  0.125 m and in about 5 % of the 4-s updates.
- **Range-rate correction:** not applied, since a rate from two quantised
  values is mostly noise (0 or ±3 cm/s). Its degradation ε_rrc is included.
  For EGNOS it is 0 as long as no IODF is missed.

## Type 7 – fast correction degradation

| Bits | Field | Scale |
|---|---|---|
| 0–3 | system latency t_lat | 1 s |
| 4–5 | IODP | |
| 6–7 | spare | |
| 8–211 | 51 × AI, 4 bits | index into the tables |

AI gives the degradation factor a (0 … 5.8 mm/s²) and I_fc, the precision
approach time-out of the fast corrections (120 … 12 s; ICAO Annex 10 App. B
table B-95, DO-229 table A-8). The en route to NPA time-out is 1.5·I_fc; the
fast corrections are broadcast at least every I_fc/2.

Checks against independent sources:
- **a column:** the factors a 0 … 5.80 mm/s² are the same as in the Wireshark
  SBAS dissector, which cites ICAO Annex 10, table B-72.
- **Meaning of I_fc:** the draft ICAO SBAS authentication SARPs (table B-92,
  note 4) define I_fc as the precision approach time-out of table B-95, with
  a maximum broadcast interval of I_fc/2.
- **I_fc column:** only the end points are confirmed. The gAGE/UPC SBAS slides
  give the precision approach time-outs from type 7 as "between 12 to 120
  sec".
- **Rows in between:** not checked against a source. For EGNOS (AI 15) only
  the last row counts.
ε_fc = a·(t − t_fc + t_lat)²/2.

- **Seen:** t_lat = 3 s; AI = 15 for every satellite (a = 5.8 mm/s², I_fc = 12 s).
  That is also the default used without type 7.

## Type 9 – GEO navigation

| Bits | Field | Scale |
|---|---|---|
| 0–7 | IODN | |
| 8–20 | t0 (time of day) | 16 s |
| 21–24 | URA | |
| 25–54, 55–84 | X, Y, 30 bits s | 0.08 m |
| 85–109 | Z, 25 bits s | 0.4 m |
| 110–126, 127–143 | Ẋ, Ẏ, 17 bits s | 0.000625 m/s |
| 144–161 | Ż, 18 bits s | 0.004 m/s |
| 162–171, 172–181 | Ẍ, Ÿ, 10 bits s | 0.0000125 m/s² |
| 182–191 | Z̈, 10 bits s | 0.0000625 m/s² |
| 192–203 | a_Gf0, 12 bits s | 2⁻³¹ s |
| 204–211 | a_Gf1, 8 bits s | 2⁻⁴⁰ s/s |

Field layout as in RTKLIB `decode_sbstype9`.

- **Use:** with `--sbas-ranging` the SBAS satellite becomes an extra
  measurement, but only if URA < 15.
- **Seen:** URA 15, with velocity, acceleration and clock all zero. Only a
  coarse position is sent; EGNOS offers no ranging. With
  `--sbas-ranging-anyway` the residuals are 1.6–2.4 km.

## Type 10 – degradation parameters

| Bits | Field | Scale |
|---|---|---|
| 0–9 | B_rrc | 0.002 m |
| 10–19 | C_ltc_lsb | 0.002 m |
| 20–29 | C_ltc_v1 | 0.00005 m/s |
| 30–38 | I_ltc_v1 | 1 s |
| 39–48 | C_ltc_v0 | 0.002 m |
| 49–57 | I_ltc_v0 | 1 s |
| 58–67 | C_geo_lsb | 0.0005 m |
| 68–77 | C_geo_v | 0.00005 m/s |
| 78–86 | I_geo | 1 s |
| 87–92 | C_er | 0.5 m |
| 93–102 | C_iono_step | 0.001 m |
| 103–111 | I_iono | 1 s |
| 112–121 | C_iono_ramp | 0.000005 m/s |
| 122 | RSS_UDRE | |
| 123 | RSS_iono | |
| 124–130 | C_covariance | 0.1 |

- **Seen:** B_rrc 0, C_ltc_lsb 0.358 m, C_ltc_v1 0.0078 m/s, I_ltc 120 s,
  C_ltc_v0 0.958 m, C_geo_lsb 0.177 m, C_geo_v 0.02 m/s, I_geo 120 s, C_er 0,
  C_iono_step 0.657 m, I_iono 300 s, C_iono_ramp 0. RSS_UDRE and RSS_iono are
  not set.

## Type 12 – SBAS network time / UTC

| Bits | Field | Scale |
|---|---|---|
| 0–23 | A1, s | 2⁻⁵⁰ s/s |
| 24–55 | A0, s | 2⁻³⁰ s |
| 56–63 | t_ot | 4096 s |
| 64–71 | WN_t (mod 256) | |
| 72–79 | Δt_LS, s | 1 s |
| 80–87 | WN_LSF | |
| 88–95 | DN | |
| 96–103 | Δt_LSF, s | 1 s |
| 104–106 | UTC standard identifier | |
| 107–126 | GPS time of week | 1 s |
| 127–136 | GPS week (mod 1024) | |
| 137 | GLONASS indicator | |

The first 104 bits have the format of the GPS UTC parameters; GPS time of week
and week number follow. The layout matches the Wireshark SBAS dissector bit
for bit. It fits the real data exactly: TOW and week match the reception time,
and Δt_LS = 18 s.

- **Use:** SNT − GPS = (A0 + A1·Δt)_SBAS − (A0 + A1·Δt)_GPS goes into the GEO
  clock for ranging. It is only used below 1 µs; SNT follows GPS time within
  50 ns. `gnsslab sbas` shows the content.
- **Seen:** SNT − UTC = 18 s + 21.4 ns, A1 −3·10⁻¹⁵, week 144 (2448 mod 256),
  GPS week 400 (2448 mod 1024), UTC standard 3.

## Type 17 – GEO almanacs

Coarse orbits of up to 3 SBAS satellites. Counted only, because GNSS-Lab
finds the SBAS satellites by searching.

## Type 18 – ionospheric grid mask

| Bits | Field |
|---|---|
| 0–3 | number of bands |
| 4–7 | band number 0–10 |
| 8–9 | IODI |
| 10–210 | 201 mask bits, one per grid point (IGP) of the band |

Bands 0–8 run north–south between 180° W and 180° E; bands 9 and 10 cover the
polar caps. The band tables are taken from RTKLIB (`src/sbas.c`,
BSD-2-Clause).

- **Seen:** bands 3, 4, 5, 6 and 9, one band at a time. Bands that are not
  yet known make type 26 unusable for 2–5 minutes after the start.

## Type 24 – mixed fast and long-term corrections

The first half has fast corrections for 6 satellites (not used here). The
second half (bits 106–211) is a long-term half as in type 25. **Seen:** not
sent by EGNOS.

## Type 25 – long-term corrections

Two halves of 106 bits. The first bit is the velocity code.

Velocity code 0 has two satellites, each with 51 bits:

| Bits | Field | Scale |
|---|---|---|
| 0–5 | mask position | |
| 6–13 | IODE | |
| 14–22, 23–31, 32–40 | δx, δy, δz, 9 bits s | 0.125 m |
| 41–50 | δa_f0, 10 bits s | 2⁻³¹ s |

At the end of the half: IODP (2 bits) and a spare bit.

Velocity code 1 has one satellite with rates:

| Bits | Field | Scale |
|---|---|---|
| 0–5 | mask position | |
| 6–13 | IODE | |
| 14–24, 25–35, 36–46 | δx, δy, δz, 11 bits s | 0.125 m |
| 47–57 | δa_f0, 11 bits s | 2⁻³¹ s |
| 58–65, 66–73, 74–81 | δẋ, δẏ, δż, 8 bits s | 2⁻¹¹ m/s |
| 82–89 | δa_f1, 8 bits s | 2⁻³⁹ s/s |
| 90–102 | t0 (time of day) | 16 s |
| 103–104 | IODP | |

Offsets count from the bit after the velocity code.

- **Use:** added to the satellite position and clock, but only if the IODE
  matches the broadcast ephemeris. Time-out 360 s.
- **Seen:** corrections in the metre range; the IODEs match the ephemerides
  decoded from the same recording.

## Type 26 – ionospheric delays

| Bits | Field | Scale |
|---|---|---|
| 0–3 | band | |
| 4–7 | block (15 IGPs each, in mask order) | |
| 8–202 | 15 × (vertical delay 9 bits, GIVEI 4 bits) | 0.125 m; 511 = not monitored |
| 203–204 | IODI | |

- **Use:** the slant delay at the pierce point (350 km) replaces Klobuchar
  for all satellites. σ² comes from GIVEI plus ε_iono. Time-out 600 s.
- **Seen:** 140–160 grid points; slant delays 0.5–1.3 m.

## Type 27 – service message (δUDRE)

| Bits | Field |
|---|---|
| 0–2 | IODS |
| 3–5 | number of service messages − 1 |
| 6–8 | service message number − 1 |
| 9–11 | number of regions (≤ 5) |
| 12–13 | priority code |
| 14–17 | δUDRE indicator inside |
| 18–21 | δUDRE indicator outside |
| 22 + 35·r … | per region: lat1 8 bits s, lon1 9 bits s, lat2 8 bits s, lon2 9 bits s [°], shape (0 triangle, 1 quadrangle) |

δUDRE factor per indicator: 1, 1.1, 1.25, 1.5, 2, 3, 4, 5, 6, 8, 10, 20, 30,
40, 50, 100. The same in the Wireshark SBAS dissector (ICAO Annex 10, table
B-74), as is the shape bit (0 triangle, 1 quadrangle).

- **Use:** σ_UDRE × δUDRE at the user position, from a complete set (all
  message numbers, one IODS). Of the regions that contain the user, the
  highest priority wins, then the smallest factor. Outside all regions the
  outside factor applies.
- **Triangle:** coordinates 1 and 2 are two corners. The third corner is
  (lat1, lon2) or (lat2, lon1); no freely available source says which. Where
  the two choices differ, the larger δUDRE is used, which is conservative.
- **Seen:** one message (1 of 1, IODS 0, priority 0) with one quadrangle
  20°–72° N, 40° W–40° E; δUDRE inside 1, outside 100. That is the EGNOS
  service area. The Stanford SBAS chapter also describes EGNOS type 27 as a box
  around Europe.

## Type 28 – clock/ephemeris covariance

This is the alternative to type 27; a provider sends one or the other. Not
sent by EGNOS, not implemented.

## Type 63 – null message

Filler without content.

## Open points

Two details could not be checked against any freely available source. Both
are in ICAO Annex 10 Volume I, Appendix B and in RTCA DO-229, which are sold
by ICAO and RTCA and were not used. Sources searched without result: the
draft ICAO SBAS authentication SARPs (icao.int), an ICAO proposal for
amendment of Annex 10 on DFMC SBAS (icao.int), the Wireshark SBAS dissector,
the gAGE/UPC SBAS slides, the Stanford SBAS chapter, Navipedia.

| Point | What is assumed | Effect for EGNOS |
|---|---|---|
| Type 7: I_fc for AI 1–13 (table B-95) | 120, 102, 90, 90, 78, 66, 54, 42, 30, 30, 18, 18, 18 s, from memory of DO-229 table A-8. Confirmed: AI 0 → 120 s, AI 15 → 12 s, and the meaning of I_fc. | None: EGNOS sends AI 15 for every satellite. Another SBAS with other AI values would get possibly wrong fast correction time-outs and ε_rrc. |
| Type 27: corners of a triangle | Coordinates 1 and 2 are corners; the third is (lat1, lon2) or (lat2, lon1). Where the two differ, the larger δUDRE is used. | None: EGNOS sends one quadrangle only. A triangle would at worst give a δUDRE that is too large, never too small. |

To close them: check against the tables in a licensed copy of Annex 10 or
DO-229, or decode an SBAS that uses other AI values or triangles
(WAAS, GAGAN and MSAS use type 28, not 27).

## Sources

The complete list for the whole project is in [references.md](references.md).


- RTCA DO-229 (SBAS MOPS), appendix A. Not available here; field layouts
  come from the sources below and from checks against real data.
- RTKLIB `src/sbas.c` (T. Takasu, BSD-2-Clause): IGP band tables, type 9 layout.
- Wireshark SBAS L1 dissector (`packet-sbas_l1.c`): type 7, 10, 12 and 27
  layouts and tables, citing ICAO Annex 10.
- J. Sanz, J. M. Juan (gAGE/UPC), SBAS lecture slides: degradation model,
  time-outs.
- [Navipedia: The EGNOS SBAS Message Format Explained](https://gssc.esa.int/navipedia/index.php/The_EGNOS_SBAS_Message_Format_Explained):
  purpose of types 12 and 27, time-outs.
- T. Walter, Stanford GPS Lab: [Satellite Based Augmentation Systems (book chapter 14)](https://web.stanford.edu/group/scpnt/gpslab/pubs/books/Chapter14SBAS.pdf):
  EGNOS without ranging, type 27 box over Europe.
- Recordings with HackRF One at JO31jf on 10 and 11 December 2026.
