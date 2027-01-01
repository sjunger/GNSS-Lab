# Stage 12: satellite status – signal and operators

Every navigation message says whether its satellite may be used. The
receiver decodes these flags anyway and leaves an unhealthy satellite out of
the position. Stage 12 collects them per satellite, writes them to an info
file and – opt-in – compares them with the status the operators publish on
the web.

## Status from the signal

| System | Flag | Source |
|---|---|---|
| GPS | 6-bit SV health, subframe 1; 8-bit health in the almanac | LNAV |
| Galileo | E1-B signal health status (HS: 0 ok, 1 out of service, 2 will be out of service, 3 in test) and data validity (DVS), word 5; health in the almanac | I/NAV |
| BeiDou | SatH1, subframe 1; health in the almanac | D1 / B-CNAV1 |

The own ephemeris of a satellite wins over the almanac (which any satellite
of the system sends for all others); the almanac fills in the satellites
that are not tracked. Every change is reported, for example
“E14: signal now healthy (was out of service, ephemeris)”.

The signals of the L5 and E5b bands have an entry of their own (`G27 L5`,
`E14 E5a`), since they carry their own health flag: GPS satellites are
healthy on L1 and flag L5 as unhealthy. Until 20 December 2026 an L5 run
overwrote the status of the satellite. No note is written when GPS L5 says
unhealthy and the operator says usable.

## Status of the operators

| System | Operator | Page | Status |
|---|---|---|---|
| GPS | US Coast Guard Navigation Center (NAVCEN) | [GPS constellation status](https://www.navcen.uscg.gov/gps-constellation): latest NANU of each satellite | from the NANU type and its time window (JDAY … – JDAY … in the subject): *not usable* during an outage and for UNUSUFN/UNUNOREF/DECOM, *outage planned* for a forecast (FCSTDV, FCSTMX, FCSTEXTD) still ahead, otherwise *usable* |
| Galileo | European GNSS Service Centre (GSC) | [Constellation information](https://www.gsc-europa.eu/system-service-status/constellation-information): status and active NAGU of each satellite | USABLE → *usable*; NOT USABLE / NOT AVAILABLE → *not usable*; TESTING, UNDER COMMISSIONING |
| BeiDou | test and assessment centre of the CSNO | no machine-readable status (and its certificate had expired on 13 December 2026) | from the signal only |

Neither page has a machine-readable form (CSV, JSON); GNSS-Lab reads the
HTML table. If an operator changes the page, the query reports “no
constellation table in the page” instead of guessing. The pages are fetched
at most once an hour (they change a few times a month) and kept in the cache
folder (`satstatus/gps.html`, `galileo.html`); if a query fails, the last
copy is used and its age noted. Nothing about the receiver is sent – a
plain request with the program name.

## Comparison and guard

| Signal | Operator | Result |
|---|---|---|
| healthy (own ephemeris) | not usable, testing, commissioning | **suspicious** – guard check *Operator status* (spoofing) |
| healthy (almanac only) | not usable | note |
| unhealthy | usable | note: the page may lag behind |
| unhealthy | not usable | agree (E14 and E18 since 2021) |

A simple spoofer generates every satellite as healthy – also one that the
operator has taken out of service. The check never goes beyond
*suspicious*: the operator page lags behind a return to service by hours.

## Info file

Live with the HackRF the status is written every minute to
`satstatus.json` in the data folder
(`~/Library/Application Support/GNSS-Lab/satstatus` on macOS), with a readable table next to it. With two HackRFs the second one writes `satstatus_b.json`:

```
GNSS-Lab satellite status, 2026-12-13 18:00:00 UTC

Sat     Signal                             Operator         Reason
E14     out of service (ephemeris)         not usable       GSAT0201 AND GSAT0202 UNAVAILABLE
E26     healthy (ephemeris)                usable
G21     healthy (almanac)                  usable           SVN81 (PRN21) UNUSABLE JDAY 326/0937 - JDAY 326/1304
…
```

The JSON holds per satellite the signal (healthy, text, source, since) and
the operator (status, NANU/NAGU type, subject, NAGU number, outage window),
plus the disagreements, notes and the credits of the sources. On recordings
nothing is written unless a file is given (`--satstatus-file`); the
operators' pages are queried only live, since they describe now and not the
time of the recording.

With BeiDou D1 or D2 received (B1I, B2I, B3I), `beidou_almanac_health` holds the 9-bit health word of
each satellite from the almanac, which tells B1I, B2I and B3I apart
([stage 22](stage22_b2i.md#health-of-the-signals-from-the-almanac)).

## Commands

```bash
gnsslab satstatus                       # operators' status: not usable and planned
gnsslab satstatus --all --json s.json   # all satellites, as JSON and s.txt
gnsslab live --satstatus-online         # compare live, guard check "Operator status"
gnsslab live --satstatus-file FILE      # info file elsewhere ('' = off)
```

User interface: check box *Operator status (online)* in tab 6, tab
*Satellite status* next to the radar (disagreements in red, satellites out
of service in grey).

## Result on 13 December 2026

| | |
|---|---|
| NAVCEN | 32 GPS satellites, all usable (latest NANUs: summaries of past outages; G21 was unusable on 22 November for 3.5 h) |
| GSC | 32 Galileo satellites, 27 usable; not usable: E01, E09 (since 17 November 2026), E14, E18, E22 |
| Signal | E14 flags itself out of service – agrees with the GSC; its OSNMA tags do not match its data ([stage 6B](stage6_galileo.md)) |

## Tests

`tests/test_satstatus.py` reads excerpts of both pages of 13 December 2026
(`tests/data/navcen_gps_constellation.html`,
`gsc_constellation_information.html`, only the status tables, with source)
and checks the status rules (outage window, until further notice, forecast
over the turn of the year), the cache and its fallback, the comparison, the
guard check and the info file. `tests/test_live.py` runs a recording with a
test page in which one of its satellites is unusable until further notice:
the guard turns *suspicious*, the info file names the disagreement.

## Limits

* The pages are HTML for people; a redesign breaks the reading until the
  parser is adapted (the query then says so).
* NAVCEN shows only the latest NANU per satellite. An outage announced in an
  earlier NANU that a later one does not repeat is not seen.
* BeiDou has no status from the operator.
