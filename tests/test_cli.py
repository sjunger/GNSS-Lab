"""Ende-zu-Ende-Tests der Kommandozeile (synth -> info -> acq)."""

import json

import pytest

from gpslab.cli import main


def test_synth_info_acq(tmp_path, capsys):
    datei = str(tmp_path / "syn.bin")
    assert main(["synth", datei, "--dauer", "0.15", "--seed", "3",
                 "--sat", "4:1200:100:47", "--sat", "11:-2500:700.5:46",
                 "--sat", "22:300:20:45", "--ppm", "1"]) == 0
    assert main(["info", datei, "--abschnitt", "0.05"]) == 0
    aus = capsys.readouterr().out
    assert "dBFS" in aus

    js = str(tmp_path / "acq.json")
    bild = str(tmp_path / "acq.png")
    assert main(["acq", datei, "--json", js, "--bild", bild]) == 0
    aus = capsys.readouterr().out
    assert "Gefunden: 3 Satelliten: 4, 11, 22" in aus
    assert "Fehlalarme: keine" in aus
    d = json.loads(open(js, encoding="utf-8").read())
    assert d["gefunden"] == [4, 11, 22]
    assert (tmp_path / "acq.png").stat().st_size > 10000


def test_datei_fehlt():
    with pytest.raises(SystemExit):
        main(["acq", "/gibt/es/nicht.bin"])


def test_zu_kurz(tmp_path):
    datei = str(tmp_path / "k.bin")
    main(["synth", datei, "--dauer", "0.05", "--anzahl", "2"])
    with pytest.raises(SystemExit, match="zu kurz"):
        main(["acq", datei])


def test_track_und_trackplot(tmp_path, capsys):
    datei = str(tmp_path / "syn.bin")
    main(["synth", datei, "--dauer", "2.5", "--seed", "5",
          "--sat", "4:1200:100:44", "--sat", "11:-2500:700.5:40"])
    js = str(tmp_path / "acq.json")
    main(["acq", datei, "--json", js])
    npz = str(tmp_path / "spur.npz")
    assert main(["track", datei, "--acq", js, "--npz", npz, "--bild",
                 str(tmp_path / "t.png"), "--prozesse", "1"]) == 0
    aus = capsys.readouterr().out
    assert aus.count("verfolgt") >= 4
    assert main(["trackplot", npz, "--kanal", "11", "--bild", str(tmp_path / "k.png")]) == 0
    assert (tmp_path / "k.png").stat().st_size > 10000


def test_nav(tmp_path, capsys):
    datei = str(tmp_path / "nav.bin")
    assert main(["synth", datei, "--dauer", "10.5", "--fs", "2e6", "--seed", "8",
                 "--tow", "300626", "--sat", "4:1200:100:44", "--sat", "11:-2500:700.5:42"]) == 0
    sz = json.loads(open(datei + ".json", encoding="utf-8").read())
    assert sz["satelliten"][0]["nav_tow_s"] == 300626.0
    js = str(tmp_path / "nav.json")
    assert main(["nav", datei, "--fs", "2e6", "--prozesse", "1", "--json", js,
                 "--bild", str(tmp_path / "nav.png")]) == 0
    aus = capsys.readouterr().out
    assert aus.count("Woche ok; Sendezeit ok") == 2
    assert "2026-12-09 11:30:30 GPS" in aus
    d = json.loads(open(js, encoding="utf-8").read())
    for k in d["kanaele"]:
        sf1 = [sf for sf in k["subframes"] if sf["id"] == 1]
        assert sf1 and all(sf1[0]["paritaet"]) and k["woche"] == 2448
        assert sf1[0]["felder"]["woche_10bit"] == 2448 % 1024
    assert (tmp_path / "nav.png").stat().st_size > 10000
