"""Tests der Stufe 4: Koordinaten, Locator, Korrekturen, Ausgleich, Ende zu Ende."""

import math

import numpy as np
import pytest

from gpslab import navigation as nv
from gpslab import position as po

T0 = 300630.0
WOCHE = 2448


def test_maidenhead():
    f = po.maidenhead_feld("JO31jf")
    assert f["lat_min"] == pytest.approx(51.208333) and f["lon_min"] == pytest.approx(6.75)
    assert po.maidenhead(f["lat"], f["lon"]) == "JO31jf"
    assert po.maidenhead(48.1462, 11.6083) == "JN58td"            # München
    assert po.maidenhead(-33.8688, 151.2093, 4) == "QF56"           # Sydney
    assert po.maidenhead(51.227728, 6.792852, 8) == "JO31jf54"
    with pytest.raises(ValueError):
        po.maidenhead_feld("JO3")


def test_koordinaten_rundreise():
    for lat, lon, h in ((51.2, 6.8, 60.0), (-33.9, 151.2, 5.0), (0.0, -170.0, 3000.0), (89.9, 10, 0)):
        lat2, lon2, h2 = po.ecef_zu_lla(po.lla_zu_ecef(lat, lon, h))
        assert (lat2, lon2) == pytest.approx((lat, lon), abs=1e-9)
        assert h2 == pytest.approx(h, abs=1e-3)
    assert np.linalg.norm(po.lla_zu_ecef(0, 0, 0)) == pytest.approx(po.WGS_A)


def test_korrekturen_groessenordnung():
    assert po.troposphaere(90.0) == pytest.approx(2.47 / 1.0121, rel=1e-6)
    assert 20 < po.troposphaere(5.0) < 30
    iono = nv.BEISPIEL_IONO_UTC
    zenit = po.klobuchar(iono, 51.2, 6.8, 0.0, 90.0, 14 * 3600) * po.C
    tief = po.klobuchar(iono, 51.2, 6.8, 0.0, 10.0, 14 * 3600) * po.C
    nacht = po.klobuchar(iono, 51.2, 6.8, 0.0, 90.0, 2 * 3600) * po.C
    assert 1.5 < zenit < 30 and tief > 2 * zenit and nacht == pytest.approx(5e-9 * po.C, rel=0.1)


def _geometrie(lat=51.2292, lon=6.7917, h=60.0, maske=5.0):
    empf = po.lla_zu_ecef(lat, lon, h)
    toe = nv.toe_fuer(T0)
    mess, ephs = [], {}
    for prn in range(1, 33):
        eph = nv.beispiel_ephemeride(prn, toe, WOCHE)
        tsv, az, el = po.signalzeit(eph, empf, T0)
        if el > maske:
            mess.append((prn, tsv))
            ephs[prn] = eph
    return empf, mess, ephs


def test_ausgleich_exakt():
    empf, mess, ephs = _geometrie()
    assert len(mess) >= 5
    uhr = 2.5e-3
    l = po.loese(mess, ephs, T0 + uhr)
    assert np.linalg.norm(l.ecef - empf) < 0.05
    assert l.uhr_m / po.C == pytest.approx(uhr, abs=1e-9)
    assert l.t_gps == pytest.approx(T0, abs=1e-9)
    assert l.rms < 0.05
    # DOP selbst nachrechnen
    h = []
    for p in l.sats:
        az, el = l.az_el[p]
        a, e = math.radians(az), math.radians(el)
        h.append([-math.cos(e) * math.sin(a), -math.cos(e) * math.cos(a), -math.sin(e), 1.0])
    q = np.linalg.inv(np.array(h).T @ np.array(h))
    assert l.dop["hdop"] == pytest.approx(math.sqrt(q[0, 0] + q[1, 1]), rel=1e-3)
    assert l.dop["vdop"] == pytest.approx(math.sqrt(q[2, 2]), rel=1e-3)
    # Ohne Atmosphärenkorrektur bleibt ein Fehler von einigen Metern
    l2 = po.loese(mess, ephs, T0 + uhr, po.Korrekturen(ionosphaere=False, troposphaere=False))
    assert 2 < np.linalg.norm(l2.ecef - empf) < 100


def test_ausreisser_und_maske():
    empf, mess, ephs = _geometrie(maske=0.0)
    hoch = max(mess, key=lambda m: po.signalzeit(ephs[m[0]], empf, T0)[2])[0]
    gestoert = [(p, t + (3e-6 if p == hoch else 0.0)) for p, t in mess]          # ≈ 900 m
    l = po.loese(gestoert, ephs, T0, maske_grad=10.0)
    assert hoch in l.verworfen and "Residuum" in l.verworfen[hoch]
    assert np.linalg.norm(l.ecef - empf) < 0.1
    tief = [p for p, (az, el) in l.az_el.items() if el < 10]
    assert all(p in l.verworfen for p in tief)
    assert po.loese(mess[:3], ephs, T0) is None


def test_kanal_interpolation():
    smp = np.arange(10) * 4000.0 + 0.5
    k = po.Kanal(1, {}, smp, np.ones(10, bool), k_marke=4, tow_marke=100.0)
    assert k.t_sv(smp[4]) == pytest.approx(100.0)
    assert k.t_sv(smp[6] + 1000) == pytest.approx(100.00225)
    assert k.t_sv(0.0) is None and k.t_sv(smp[-1] + 1) is None


def test_pruefung():
    z = {"breite": 51.2277, "laenge": 6.7929, "hoehe": 100.0, "residuen_rms_m": 2.0,
         "dop": {"pdop": 3.0}, "uhrdrift_ppm": 0.35,
         "doppler": {"quarz_ppm": 0.345, "streuung_hz": 0.2}}
    assert all(p["ok"] for p in po.pruefe(z, "JO31jf"))
    z["laenge"] = 7.5                                   # ≈ 50 km daneben
    erg = po.pruefe(z, "JO31jf")
    assert not erg[0]["ok"] and "außerhalb" in erg[0]["text"]


@pytest.fixture(scope="module")
def pos_datei(tmp_path_factory):
    from gpslab.signalgen import erzeuge_datei
    f = po.maidenhead_feld("JO31jf")
    sz, empf = po.szenario_aus_bahnen(f["lat"] + 0.01, f["lon"] - 0.02, 75.0, T0 - 3.0, 21.5,
                                      fs=2e6, max_sats=5, ppm=0.5, seed=4)
    pfad = str(tmp_path_factory.mktemp("pos") / "pos.bin")
    erzeuge_datei(pfad, sz, 21.5)
    return pfad, sz, empf


def test_ende_zu_ende(pos_datei):
    from gpslab.tracking import KanalStart, TrackParameter, verfolge
    pfad, sz, empf = pos_datei
    assert len(sz.sats) == 5
    spuren = [verfolge(pfad, KanalStart(s.prn, sz.gemessener_doppler(s),
                                        s.code_phase * sz.fs / 1.023e6), TrackParameter(fs=sz.fs))
              for s in sz.sats]
    navk = nv.dekodiere(spuren)
    kan, hinweise = po.kanaele_aus(spuren, navk)
    assert len(kan) == 5, hinweise
    ls = po.positionen(kan, sz.fs, 1.0)
    assert len(ls) >= 15
    z = po.zusammenfassung(ls, "JO31jf", WOCHE, None, kan)
    assert np.linalg.norm(np.array(z["ecef"]) - empf) < 5.0
    assert z["uhrdrift_ppm"] == pytest.approx(0.5, abs=0.01)
    assert z["doppler"]["quarz_ppm"] == pytest.approx(0.5, abs=0.01)
    assert all(p["ok"] for p in z["pruefung"])
    assert z["gps_zeit"].startswith("2026-12-09 11:30:")


def test_cli_pos(pos_datei, tmp_path, capsys):
    import json
    from gpslab.cli import main
    pfad, sz, empf = pos_datei
    js = str(tmp_path / "pos.json")
    assert main(["pos", pfad, "--fs", "2e6", "--prozesse", "1", "--json", js,
                 "--bild", str(tmp_path / "pos.png")]) == 0
    aus = capsys.readouterr().out
    assert "Locator JO31" in aus and "✗" not in aus
    d = json.loads(open(js, encoding="utf-8").read())
    assert np.linalg.norm(np.array(d["zusammenfassung"]["ecef"]) - empf) < 5.0
    assert (tmp_path / "pos.png").stat().st_size > 20000
