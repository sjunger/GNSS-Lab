"""Tests of stage 11: online ADS-B data of aircraft as a guard source.

No network: the answers are invented (adsb.example_answer) in the readsb
format of adsb.lol and adsb.fi."""

import pytest

from gnsslab import adsb
from gnsslab import guard as gd

NOW = 1_797_000_000.0
LAT0, LON0 = 54.5, 19.5          # a test area, not a user location


def test_centre_is_rounded_in_the_query():
    assert adsb.round_centre(54.73, 19.26) == (54.5, 19.5)
    assert adsb.round_centre(54.76, -179.9) == (55.0, -180.0)
    url = adsb.query_url(54.734, 19.262, 400)
    assert url == "https://api.adsb.lol/v2/point/54.5/19.5/250"          # radius capped
    assert adsb.query_url(54.734, 19.262, 100, "adsb.fi") == \
        "https://opendata.adsb.fi/api/v3/lat/54.5/lon/19.5/dist/100"
    assert "54.734" not in adsb.query_url(54.734, 19.262, step=0.5)
    with pytest.raises(ValueError):
        adsb.query_url(0, 0, source="elsewhere")


def test_parse_keeps_own_gnss_positions():
    data = adsb.example_answer(NOW, LAT0, LON0, n=4)
    data["ac"] += [
        {"hex": "aa0001", "type": "mlat", "lat": LAT0, "lon": LON0, "nic": 0, "nac_p": 0},
        {"hex": "aa0002", "type": "adsb_icao", "version": 0, "lat": LAT0, "lon": LON0,
         "nic": 0, "nac_p": 0},                                 # ADS-B version 0: no NACp
        {"hex": "aa0003", "type": "adsb_icao", "lat": LAT0, "lon": LON0, "seen_pos": 90},
        {"hex": "aa0004", "type": "adsb_icao"},                  # no position
    ]
    now, acs = adsb.parse(data)
    assert now == pytest.approx(NOW)                            # milliseconds → seconds
    assert len(acs) == 6                                        # old and position-less dropped
    assert sum(a.adsb for a in acs) == 4
    z = adsb.Watch().assess(data)
    assert z.n_adsb == 4 and not z.degraded and z.jam_level == 0


@pytest.mark.parametrize("degraded, level", [(0, 0), (1, 0), (3, 1), (6, 2)])
def test_jamming_indicator(degraded, level):
    z = adsb.Watch().assess(adsb.example_answer(NOW, LAT0, LON0, n=20, degraded=degraded))
    assert z.n_adsb == 20 and len(z.degraded) == degraded and z.jam_level == level
    assert f"{degraded} of 20 aircraft" in z.jam_text


def test_lost_gnss_counts_and_too_few_aircraft():
    z = adsb.Watch().assess(adsb.example_answer(NOW, LAT0, LON0, n=10, lost=3))
    assert len(z.lost) == 3 and len(z.degraded) == 3 and z.jam_level == 2
    assert "3 lost it" in z.jam_text
    z = adsb.Watch().assess(adsb.example_answer(NOW, LAT0, LON0, n=3, degraded=3))
    assert z.jam_level == 0 and "too few" in z.jam_text


def test_spoofing_indicators():
    # three aircraft at one point at different heights
    z = adsb.Watch().assess(adsb.example_answer(NOW, LAT0, LON0, n=10, spoof_cluster=3))
    assert len(z.spoofed) == 3 and z.spoof_level == 2 and "same point" in z.spoof_text
    # good integrity again, but 300 km from the last good position after 60 s
    data = adsb.example_answer(NOW, LAT0, LON0, n=10)
    a = data["ac"][0]
    a.update(gpsOkBefore=(NOW - 60) * 1000.0, gpsOkLat=a["lat"] - 2.7, gpsOkLon=a["lon"])
    z = adsb.Watch().assess(data)
    assert z.spoof_level == 1 and "last good GNSS position" in z.spoof_text
    # a jump between two queries 5 minutes apart
    w = adsb.Watch()
    first = adsb.example_answer(NOW, LAT0, LON0, n=10)
    w.assess(first)
    second = adsb.example_answer(NOW + 300, LAT0, LON0, n=10)
    second["ac"][1]["lat"] = first["ac"][1]["lat"] + 4.0          # 445 km in 300 s
    for x, y in zip(first["ac"][2:], second["ac"][2:]):            # the others stay put
        y["lat"], y["lon"] = x["lat"], x["lon"]
    second["ac"][0]["lat"], second["ac"][0]["lon"] = first["ac"][0]["lat"], first["ac"][0]["lon"]
    z = w.assess(second)
    assert [x.hex for x, _ in z.spoofed] == [second["ac"][1]["hex"]]
    assert "jumped" in z.spoof_text


def test_guard_takes_the_region_as_context():
    g = gd.Guard(2e6)
    z = adsb.Watch().assess(adsb.example_answer(NOW, LAT0, LON0, n=20, degraded=8,
                                                spoof_cluster=3))
    assert z.jam_level == 2 and z.spoof_level == 2
    g.aircraft(10.0, z)
    light = g.traffic_light()
    assert light["level"] == 1 and light["jamming"] == 1 and light["spoofing"] == 1
    assert "(aircraft in the region)" in light["text"]
    checks = {c["key"]: c for c in g.state()["checks"]}
    assert checks["aircraft"]["level"] == 2 and checks["aircraft_pos"]["level"] == 2
    # own measurements in alarm: the light follows them
    g._set(11.0, "level", 2, "level +12 dB")
    assert g.traffic_light()["level"] == 2
    assert "(aircraft in the region)" not in g.traffic_light()["text"]


def test_as_dict_has_relative_positions_and_credit():
    z = adsb.Watch().assess(adsb.example_answer(NOW, LAT0, LON0, n=5, degraded=1))
    d = z.as_dict(LAT0, LON0)
    assert len(d["points"]) == 5 and {p["q"] for p in d["points"]} == {"good", "degraded"}
    assert all(abs(p["e"]) < 200 and abs(p["n"]) < 200 for p in d["points"])
    assert "ODbL" in d["credit"] and "lat" not in d["points"][0]

