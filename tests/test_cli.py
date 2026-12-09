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
