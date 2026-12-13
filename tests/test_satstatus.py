"""Stage 12: satellite status from the signal and from the operators."""

import datetime as dt
import json
import os

import pytest

from gnsslab import guard as gd
from gnsslab import position as po
from gnsslab import satstatus as ss

DATA = os.path.join(os.path.dirname(__file__), "data")
NOW = dt.datetime(2026, 12, 13, 18, 0, tzinfo=dt.timezone.utc).timestamp()


def _page(name):
    with open(os.path.join(DATA, name), encoding="utf-8") as fh:
        return fh.read()


def navcen_row(prn, start, typ, subject):
    cell = '<td headers="view-field-{}-table-column" class="x">{}</td>'
    return "<tr>" + "".join(cell.format(h, v) for h, v in (
        ("gps-con-plane", "A"), ("gps-con-slot", "1"), ("gps-svn", "99"), ("gps-prn", prn),
        ("gps-con-block-type", "IIF"), ("gps-con-clock", "RB"),
        ("nanu-outage-start-date", start), ("nanu-type", typ),
        ("nanu-subject", subject))) + "</tr>"


def navcen_page(*rows):
    return ('<table><thead><tr><th id="view-field-gps-prn-table-column">PRN</th></tr></thead>'
            "<tbody>" + "".join(rows) + "</tbody></table>")


def test_navcen_page_of_13_december():
    """Real table (excerpt of 13 Dec 2026): 32 satellites, all usable then; the
    latest NANUs are summaries of past outages."""
    g = ss.parse_navcen(_page("navcen_gps_constellation.html"), NOW)
    assert len(g) == 32 and set(g) == {f"G{p:02d}" for p in range(1, 33)}
    assert all(r["status"] == ss.USABLE for r in g.values())
    assert g["G21"]["type"] == "UNUSABLE" and "JDAY 326/0937" in g["G21"]["subject"]
    # during that outage (22 Nov 2026, 09:37–13:04 UTC) G21 was not usable
    t = dt.datetime(2026, 11, 22, 11, 0, tzinfo=dt.timezone.utc).timestamp()
    assert ss.parse_navcen(_page("navcen_gps_constellation.html"), t)["G21"]["status"] == \
        ss.NOT_USABLE


def test_navcen_status_rules():
    page = navcen_page(
        navcen_row("5", "20 DEC 2026", "FCSTDV", "SVN50 (PRN05) FORECAST OUTAGE JDAY 354/1200 - "
                                                 "JDAY 355/0100"),
        navcen_row("7", "01 JAN 2020", "UNUSUFN", "SVN48 (PRN07) UNUSABLE UNTIL FURTHER NOTICE"),
        navcen_row("9", "30 DEC 2026", "FCSTMX", "SVN68 (PRN09) FORECAST OUTAGE JDAY 364/2200 - "
                                                 "JDAY 001/0300"))
    g = ss.parse_navcen(page, NOW)
    assert g["G05"]["status"] == ss.PLANNED and g["G07"]["status"] == ss.NOT_USABLE
    assert g["G09"]["end"] > g["G09"]["start"]                  # over the turn of the year
    t = dt.datetime(2026, 12, 20, 18, 0, tzinfo=dt.timezone.utc).timestamp()
    assert ss.parse_navcen(page, t)["G05"]["status"] == ss.NOT_USABLE
    with pytest.raises(ss.FetchError):
        ss.parse_navcen("<html>maintenance</html>")


def test_gsc_page_of_13_december():
    e = ss.parse_gsc(_page("gsc_constellation_information.html"))
    assert len(e) == 32
    bad = {k for k, r in e.items() if r["status"] != ss.USABLE}
    assert bad == {"E01", "E09", "E14", "E18", "E22"}
    assert e["E14"]["name"] == "GSAT0202" and e["E14"]["nagu"] == "2021008"
    assert e["E09"]["type"] == "UNP_UNUFN" and "2026-11-17" in e["E09"]["subject"]
    assert e["E11"]["status"] == ss.USABLE and e["E11"]["subject"] is None


def test_sat_names():
    assert ss.sat_name(5) == "G05" and ss.sat_name(po.GAL_ID + 14) == "E14"
    assert ss.sat_name(po.B1I_ID + 27) == "C27" and ss.sat_name(po.E5A_ID + 14) == "E14"
    assert ss.sat_name(po.L5_ID + 5) == "G05" and ss.sat_name(po.SBAS_ID + 123) is None


def test_signal_status_changes_and_ephemeris_wins():
    s = ss.SignalStatus()
    e14 = po.GAL_ID + 14
    assert s.update(NOW, e14, "galileo", {"health": 1, "e1b_hs": 1, "e1b_dvs": 0},
                    "ephemeris") is None
    assert s.sats["E14"]["text"] == "out of service" and not s.sats["E14"]["healthy"]
    # an almanac of another satellite does not overwrite the own ephemeris
    assert s.update(NOW + 60, e14, "galileo", {"health": 0}, "almanac") is None
    assert s.sats["E14"]["source"] == "ephemeris"
    msg = s.update(NOW + 120, e14, "galileo", {"health": 0, "e1b_hs": 0, "e1b_dvs": 0},
                   "ephemeris")
    assert msg == "E14: signal now healthy (was out of service, ephemeris)"
    assert s.sats["E14"]["since"] == NOW + 120 and len(s.changes) == 1
    s.update(NOW, 7, "gps", {"health": 63}, "almanac")
    assert s.sats["G07"]["text"] == "unhealthy (health 63)"


def test_compare_and_guard():
    signal = {"E14": {"healthy": False, "text": "out of service", "source": "ephemeris"},
              "E09": {"healthy": True, "text": "healthy", "source": "ephemeris"},
              "E22": {"healthy": True, "text": "healthy", "source": "almanac"},
              "G05": {"healthy": False, "text": "unhealthy (health 1)", "source": "ephemeris"},
              "C27": {"healthy": True, "text": "healthy", "source": "ephemeris"}}
    op = ss.parse_gsc(_page("gsc_constellation_information.html"))
    op = {k: dict(r, source="GSC") for k, r in op.items()}
    op["G05"] = {"status": ss.USABLE, "source": "NAVCEN"}
    f = {x["sat"]: x for x in ss.compare(signal, op, used={"E09"})}
    assert "E14" not in f                                  # both: not usable
    assert f["E09"]["level"] == 1 and "used for the position" in f["E09"]["text"]
    assert f["E22"]["level"] == 0                          # only the almanac says healthy
    assert f["G05"]["level"] == 0 and "may lag" in f["G05"]["text"]
    assert "C27" not in f                                  # no operator status
    g = gd.Guard(2e6)
    g.operator(10.0, list(f.values()))
    assert g.p["operator"].level == 1 and "E09" in g.p["operator"].text
    assert g.traffic_light()["level"] == 1
    g.operator(20.0, [])
    assert g.p["operator"].text == "signal and operators agree"


def test_operator_status_cache_and_fallback(tmp_path):
    pages = {ss.SOURCES["gps"]["url"]: _page("navcen_gps_constellation.html"),
             ss.SOURCES["galileo"]["url"]: _page("gsc_constellation_information.html")}
    asked = []

    def fetch(url):
        asked.append(url)
        return pages[url]

    op, notes = ss.operator_status(("gps", "galileo", "beidou"), cache=str(tmp_path),
                                   now=NOW, fetch=fetch)
    assert len(op) == 64 and len(asked) == 2 and op["E14"]["source"] == "GSC"
    assert any("beidou" in n and "signal only" in n for n in notes)
    op, _ = ss.operator_status(("gps", "galileo"), cache=str(tmp_path), fetch=fetch)
    assert len(asked) == 2                                 # younger than an hour: cache

    def broken(url):
        raise ss.FetchError("HTTP 503")
    os.utime(tmp_path / "gps.html", (NOW - 7200, NOW - 7200))
    op, notes = ss.operator_status(("gps",), cache=str(tmp_path), fetch=broken,
                                   now=NOW)
    assert len(op) == 32 and any("HTTP 503" in n and "copy of 2 h ago" in n for n in notes)
    op, notes = ss.operator_status(("gps",), cache=str(tmp_path / "empty"), fetch=broken)
    assert op == {} and "query failed (HTTP 503)" in notes[0]


def test_info_file(tmp_path):
    signal = {"E14": {"healthy": False, "text": "out of service", "source": "ephemeris",
                      "since": NOW, "system": "galileo"}}
    op = {k: dict(r, source="GSC") for k, r in
          ss.parse_gsc(_page("gsc_constellation_information.html")).items()}
    d = ss.info(signal, op, [], ["a note"], NOW)
    path = tmp_path / "status" / "satstatus.json"
    ss.write_info(str(path), d)
    back = json.loads(path.read_text())
    assert back["satellites"]["E14"]["signal"]["text"] == "out of service"
    assert back["satellites"]["E14"]["operator"]["status"] == "not usable"
    assert back["time"] == "2026-12-13 18:00:00 UTC"
    txt = (tmp_path / "status" / "satstatus.txt").read_text()
    assert "E14  out of service (ephemeris)" in txt and "GSAT0201 AND GSAT0202" in txt
    assert "European GNSS Service Centre" in txt and "a note" in txt
