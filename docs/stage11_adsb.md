# Stage 11: aircraft as GNSS observers (online ADS-B data)

Every aircraft with ADS-B broadcasts its position together with values that
say how good its own GNSS position is. Under jamming the receivers on board
lose their fix, and these values fall. Aircraft at 10 km height see a jammer
on the ground from several hundred kilometres away, so the share of aircraft
in a region with degraded values is an early warning of **regional**
jamming, independent of the own receiver. Public jamming maps such as
gpsjam.org are built the same way.

GNSS-Lab does not receive 1090 MHz itself in this stage. It queries
community networks of ADS-B receivers over the internet and gives the result
to the guard (stage 6A) as two additional checks. Receiving ADS-B with the
HackRF is on the wish list (see the README).

## Quality values in ADS-B

| Value | Meaning | Limit used here |
|---|---|---|
| NIC (Navigation Integrity Category) | radius of containment: NIC 7 = within 0.2 NM (370 m), NIC 8 = 0.1 NM (185 m), NIC 0 = unknown | NIC < 7 counts as degraded |
| NACp (Navigation Accuracy Category for Position) | 95 % error bound: NACp 8 = 93 m, 9 = 30 m, 10 = 10 m, 11 = 3 m, 0 = unknown | NACp < 8 counts as degraded |
| SIL (Source Integrity Level) | probability that the NIC radius is exceeded | shown only |
| `gpsOkBefore`, `gpsOkLat`, `gpsOkLon` | set by the network software (readsb) when an aircraft loses GNSS: until when and where it was still good; kept for 15 minutes | counts as lost |

Only positions from the aircraft's own GNSS are counted: ADS-B and ADS-R
with a 24-bit address. MLAT positions (computed by the network from arrival
times), TIS-B (radar tracks) and ADS-B version 0 (no NACp) are left out, as
are positions older than 60 s.

## Indicators

**Jamming** (check *Aircraft GNSS (ADS-B)*): share of degraded aircraft
among at least 5 aircraft in the circle.

| Level | Condition |
|---|---|
| normal | less than 10 %, or fewer than 2 aircraft |
| suspicious | at least 10 % and at least 2 aircraft |
| alarm | at least 30 % and at least 3 aircraft |

**Spoofing** (check *Aircraft positions (ADS-B)*). Spoofing can leave NIC
and NACp good; the positions give it away:

* an aircraft reports good integrity again, but stands far from its last
  position with good GNSS – farther than it can have flown since;
* several aircraft at one point (within 2 km) but at heights more than
  3000 ft apart;
* an aircraft has jumped between two queries farther than 1.5 times its
  ground speed plus 150 kt allow.

One aircraft makes the check *suspicious*, three make it *alarm*.

**Regional context.** Both checks describe the region, not the own
receiver. On their own they raise the overall light of the guard to
*suspicious* at most, with the note "(aircraft in the region)". If the own
checks are in alarm, the light follows them. Together they help to tell
causes apart: own values and the aircraft fall together – regional jamming
is very likely; only the own values fall – the cause is more likely local
(antenna, a device nearby, shadowing).

## Sources and privacy

| Service | Query | Terms |
|---|---|---|
| adsb.lol (default) | `https://api.adsb.lol/v2/point/LAT/LON/RADIUS` | data under ODbL 1.0; 500 queries a day per address without a key |
| adsb.fi | `https://opendata.adsb.fi/api/v3/lat/LAT/lon/LON/dist/RADIUS` | personal non-commercial use only; 1 query per second; cite adsb.fi with a link |

Both answer in the readsb/ADSBexchange v2 format. GNSS-Lab asks every
5 minutes (288 queries a day) for a circle of 150 NM (278 km, at most 250).

The query contains the centre of the circle. It is **rounded to 0.5°**
(about 55 km in latitude), from the first own position fix (live) or the
given locator or point (`gnsslab adsb`). Nothing else is sent; the user
agent is `GNSS-Lab/VERSION`. The function is **off** by default. In the user
interface the aircraft are shown relative to the rounded centre, in
kilometres.

Live operation uses the online data only with the HackRF: the data is of
now and would not fit a recording that is replayed.

## Limits

* Aircraft have better antennas and filters, often several frequencies, and
  react to other jammers than a HackRF behind a window.
* Small local jammers (a jammer in a car nearby) are not seen by aircraft.
* Traffic is thin at night; with fewer than 5 aircraft there is no
  statement.
* One aircraft with degraded values may just have an equipment fault – only
  the share over many aircraft says something.
* The networks only see aircraft that one of their volunteer receivers
  hears; coverage differs by region.

## Use

```
gnsslab adsb --locator JN58 --radius 150 --list   # one query, assessment, list
gnsslab adsb --center 54.5,19.5 --source adsb.fi  # another centre and source
gnsslab live --adsb                                # as a guard source in live operation
```

User interface: tab *6 · Live*, check box **Aircraft (online)**. The guard
table shows the two checks; the tab **Aircraft** next to *Cloud*, *Radar*
and *BeiDou D2* shows the summary and a map of the aircraft (green good,
orange degraded, red lost, purple implausible position).

## Check

Example from the development (13 December 2026, a test area over the Gulf
of Gdańsk, known for jamming from the Kaliningrad region; not the location
of GNSS-Lab): 5 of 23 aircraft within 120 NM reported degraded GNSS (22 %),
one had lost it – the jamming indicator was *suspicious*, the positions
plausible.

Tests (`tests/test_adsb.py`, `tests/test_live.py`) use invented answers in
the same format: rounding of the query, filtering, the three levels, lost
GNSS, the three spoofing patterns, the guard's regional cap and the hand-over
in live operation.
