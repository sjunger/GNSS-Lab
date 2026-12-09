"""Tests der Stufe 5: Ringpuffer, Quellen, Zwischenspeicher, Live-Empfänger."""

import json
import os
import stat
import sys

import numpy as np
import pytest

from gpslab import hackrf, live
from gpslab import navigation as nv
from gpslab import position as po
from gpslab.tracking import DatenVerloren, KanalStart, Kanalverfolger, TrackParameter, verfolge

T_START = 300626.0
WOCHE = 2448


def test_ringpuffer():
    r = live.Ringpuffer(1000, 1.0)                   # 1000 Samples
    a = (np.arange(700) + 1j).astype(np.complex64)
    r.schreibe(0, a)
    assert r.ende == 700 and r.anfang == 0
    np.testing.assert_allclose(r.get(10, 5) - r.get(10, 5).mean(), a[10:15] - a[10:15].mean())
    r.schreibe(700, a)                               # Überlauf: Ring wickelt um
    assert r.ende == 1400 and r.anfang == 400
    x = r.get(950, 100)                              # über die Ringgrenze
    assert x.size == 100 and np.allclose(np.diff(x.real)[:49], 1)
    with pytest.raises(DatenVerloren):
        r.get(399, 10)
    with pytest.raises(DatenVerloren):
        r.get(1395, 10)
    r.schreibe(1500, a[:100])                        # Lücke von 100 Samples
    assert r.luecken == 100 and r.ende == 1600
    assert np.all(r.get(1400, 100) == 0)


def test_befehl_live():
    par = hackrf.AufnahmeParameter(dauer=None)
    b = hackrf.befehl("-", par)
    assert b[1:3] == ["-r", "-"] and "-n" not in b
    with pytest.raises(hackrf.SendeVerbot):
        hackrf.pruefe_nur_empfang(b + ["-x", "20"])


def test_zwischenspeicher(tmp_path):
    pfad = str(tmp_path / "unter" / "eph.json")
    sp = live.Ephemeridenspeicher(pfad)
    eph = nv.beispiel_ephemeride(7, nv.toe_fuer(T_START), WOCHE)
    eph["woche"] = WOCHE
    sp.merke(7, eph)
    sp.merke_iono(dict(nv.BEISPIEL_IONO_UTC))
    neu = live.Ephemeridenspeicher(pfad)
    t = WOCHE * nv.WOCHE_S + eph["toe"]
    assert neu.gueltige(t - 3600)[7]["sqrt_a"] == pytest.approx(eph["sqrt_a"])
    assert neu.gueltige(t + 3 * 3600) == {}
    assert neu.iono_utc["alpha0"] == pytest.approx(nv.BEISPIEL_IONO_UTC["alpha0"])
    assert live.Ephemeridenspeicher(str(tmp_path / "fehlt.json")).ephemeriden == {}


@pytest.fixture(scope="module")
def live_datei(tmp_path_factory):
    """Bahnkonsistentes Signal, 25 s, 2 MS/s: Subframe 1–3 ab 4 s."""
    from gpslab.signalgen import erzeuge_datei
    f = po.maidenhead_feld("JO31jf")
    sz, empf = po.szenario_aus_bahnen(f["lat"] + 0.01, f["lon"] - 0.02, 75.0, T_START, 25.0,
                                      fs=2e6, max_sats=5, ppm=0.5, seed=4)
    pfad = str(tmp_path_factory.mktemp("live") / "live.bin")
    erzeuge_datei(pfad, sz, 25.0)
    return pfad, sz, empf


def test_verfolger_stueckweise(live_datei):
    """Blockweise mit begrenztem Fenster ergibt dieselben Werte wie am Stück."""
    from gpslab.tracking import _Leser
    pfad, sz, _ = live_datei
    s = sz.sats[0]
    start = KanalStart(s.prn, sz.gemessener_doppler(s), s.code_phase * sz.fs / 1.023e6)
    par = TrackParameter(fs=sz.fs, dauer=14.0)
    ganz = verfolge(pfad, start, par)
    v = Kanalverfolger(_Leser(pfad, "int8", int(0.25 * sz.fs)), start, par, fenster_ms=2000)
    ende = start.code_start_sample + 14.0 * sz.fs
    e = 0
    while e + 77777 < ende:
        e += 77777
        v.weiter(e)
    st = v.spur()
    assert v.k0 > 0 and st.bitgrenze == (ganz.bitgrenze - v.k0) % 20
    n = len(st)
    for f in ("sample", "ip", "qp", "f_traeger", "traegerphase", "modus"):
        np.testing.assert_array_equal(st.daten[f], ganz.daten[f][v.k0:v.k0 + n])


def _gps_unix(tow):
    return nv.GPS_EPOCHE.timestamp() + WOCHE * nv.WOCHE_S + tow - po.SCHALTSEKUNDEN_STANDARD


def test_live_kalt_und_warm(live_datei, tmp_path, capsys):
    from gpslab.cli import main
    pfad, sz, empf = live_datei
    eph = str(tmp_path / "eph.json")
    js = str(tmp_path / "live.json")
    # Kaltstart über die Kommandozeile; Ephemeriden in den Zwischenspeicher
    assert main(["live", "--datei", pfad, "--fs", "2e6", "--tempo", "0", "--speicher", eph,
                 "--json", js, "--takt", "100"]) == 0
    aus = capsys.readouterr().out
    assert "Erste Position nach 2" in aus and "✗" not in aus, aus
    d = json.loads(open(js, encoding="utf-8").read())
    assert len(d["epochen"]) >= 1
    assert np.linalg.norm(np.array(d["zusammenfassung"]["ecef"]) - empf) < 10.0
    assert len(json.loads(open(eph, encoding="utf-8").read())["ephemeriden"]) == 5

    # Warmstart: Ephemeriden aus dem Speicher -> Position nach der ersten Zeitmarke
    q = live.DateiQuelle(pfad, sz.fs, tempo=0, referenzzeit=_gps_unix(T_START + 20))
    meld = []
    e = live.LiveEmpfaenger(q, live.LiveParameter(fs=sz.fs, speicher=eph, warte_auf_suche=True),
                            meldung=meld.append)
    z = e.lauf()
    assert z["erste_position_s"] < 9.0, meld
    assert len(e.loesungen) >= 15
    fehler = [np.linalg.norm(l.ecef - empf) for l in e.loesungen]
    assert np.median(fehler) < 6.0
    zz = z["zusammenfassung"]
    assert zz["uhrdrift_ppm"] == pytest.approx(0.5, abs=0.02)
    assert zz["doppler"]["quarz_ppm"] == pytest.approx(0.5, abs=0.01)
    assert all(p["ok"] for p in zz["pruefung"])
    assert {k["ephemeride"] for k in z["kanaele"]} == {"empfangen"}
    assert any("Zwischenspeicher" in m for m in meld)
    assert z["verworfen_s"] == 0 and z["luecken_s"] == 0


ERSATZ_LIVE = r'''#!{python}
# Ersatz für hackrf_transfer im Live-Betrieb: gibt eine Datei auf stdout aus, sendet nichts.
import os, sys, time
a = sys.argv[1:]
assert "-t" not in a and a[a.index("-r") + 1] == "-" and "-n" not in a
daten = open(os.environ["GPSLAB_ERSATZ_DATEI"], "rb").read()
for i in range(0, len(daten), 200000):
    sys.stdout.buffer.write(daten[i:i + 200000])
    sys.stdout.buffer.flush()
    print("0.2 MB / 0.025 sec = 8.0 MB/second, average power -34.5 dBfs", file=sys.stderr,
          flush=True)
    time.sleep(0.005)
'''


@pytest.mark.skipif(sys.platform.startswith("win"), reason="Ersatzskript braucht ein Unix-Shebang")
def test_hackrf_quelle(tmp_path, monkeypatch):
    prog = tmp_path / "hackrf_transfer"
    prog.write_text(ERSATZ_LIVE.replace("{python}", sys.executable))
    prog.chmod(prog.stat().st_mode | stat.S_IXUSR)
    roh = (np.random.default_rng(3).standard_normal(2 * 300000) * 10).astype(np.int8)
    datei = tmp_path / "ein.bin"
    roh.tofile(datei)
    monkeypatch.setenv("GPSLAB_ERSATZ_DATEI", str(datei))
    mit = str(tmp_path / "mitschnitt.bin")
    q = live.HackRFQuelle(hackrf.AufnahmeParameter(fs=2e6), mitschnitt=mit, programm=str(prog))
    assert "-n" not in q.befehl and q.befehl[1:3] == ["-r", "-"]
    q.start()
    q.warte(20)
    bloecke = q.hole(10000)
    assert q.fehler is None
    iq = np.concatenate([b for _, b in bloecke])
    assert iq.size == 300000 and bloecke[1][0] == bloecke[0][1].size
    np.testing.assert_array_equal(iq.real, roh[0::2])
    assert q.info.get("dbfs") == -34.5
    assert open(mit, "rb").read() == datei.read_bytes()


class _MitAusfall(live.DateiQuelle):
    """Spielt die Datei ab und liefert danach nur noch Rauschen (Antenne abgedeckt)."""

    def _lauf(self):
        super()._lauf()
        rng = np.random.default_rng(5)
        for _ in range(int(15.0 / 0.05)):
            if self._stopp.is_set():
                return
            self._liefere((rng.standard_normal(self.block) * 8
                           + 1j * rng.standard_normal(self.block) * 8).astype(np.complex64))


def test_ausfall_und_diagnose(live_datei, tmp_path):
    """Warmstart aus selbst gefülltem Speicher, dann Signalausfall: Diagnose und veraltete Position."""
    pfad, sz, empf = live_datei
    eph = str(tmp_path / "eph.json")
    sp = live.Ephemeridenspeicher(eph)
    for s in sz.sats:
        e = nv.beispiel_ephemeride(s.prn, nv.toe_fuer(T_START), WOCHE)
        e["woche"] = WOCHE
        sp.merke(s.prn, e)
    q = _MitAusfall(pfad, sz.fs, tempo=0, dauer=14.0, referenzzeit=_gps_unix(T_START + 10))
    meld = []
    e = live.LiveEmpfaenger(q, live.LiveParameter(fs=sz.fs, speicher=eph, warte_auf_suche=True,
                                                  nachsuche_alle_s=1000),
                            meldung=meld.append)
    z = e.lauf()
    text = "\n".join(meld)
    assert z["erste_position_s"] < 9.0, text
    assert z["kanaele"] == [] and len(z["verloren"]) == 5, text
    assert "C/N0 zuletzt" in text and "mehrere Satelliten innerhalb von 15 s" in text
    l = z["loesung"]
    assert l["alter_s"] > 4.0 and z["hinweis"].startswith("0 von 4")
    assert l["uhrzeit_utc"] == live._uhrzeit(l and e.loesungen[-1].t_gps - 18)
    assert e.woche == WOCHE and l["gps_zeit"].startswith("2026-12-09")
