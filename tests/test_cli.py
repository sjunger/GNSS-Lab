"""End-to-end tests of the command line (synth -> info -> acq)."""

import json

import pytest

from gnsslab.cli import main


def test_synth_info_acq(tmp_path, capsys):
    path = str(tmp_path / "syn.bin")
    assert main(["synth", path, "--duration", "0.15", "--seed", "3",
                 "--sat", "4:1200:100:47", "--sat", "11:-2500:700.5:46",
                 "--sat", "22:300:20:45", "--ppm", "1"]) == 0
    assert main(["info", path, "--section", "0.05"]) == 0
    out = capsys.readouterr().out
    assert "dBFS" in out

    js = str(tmp_path / "acq.json")
    img = str(tmp_path / "acq.png")
    assert main(["acq", path, "--json", js, "--save", img]) == 0
    out = capsys.readouterr().out
    assert "Found: 3 satellites: 4, 11, 22" in out
    assert "false alarms: none" in out
    d = json.loads(open(js, encoding="utf-8").read())
    assert d["found"] == [4, 11, 22]
    assert (tmp_path / "acq.png").stat().st_size > 10000


def test_file_missing():
    with pytest.raises(SystemExit):
        main(["acq", "/does/not/exist.bin"])


def test_too_short(tmp_path):
    path = str(tmp_path / "k.bin")
    main(["synth", path, "--duration", "0.05", "--count", "2"])
    with pytest.raises(SystemExit, match="too short"):
        main(["acq", path])


def test_track_and_trackplot(tmp_path, capsys):
    path = str(tmp_path / "syn.bin")
    main(["synth", path, "--duration", "2.5", "--seed", "5",
          "--sat", "4:1200:100:44", "--sat", "11:-2500:700.5:40"])
    js = str(tmp_path / "acq.json")
    main(["acq", path, "--json", js])
    npz = str(tmp_path / "tracks.npz")
    assert main(["track", path, "--acq", js, "--npz", npz, "--save",
                 str(tmp_path / "t.png"), "--processes", "1"]) == 0
    out = capsys.readouterr().out
    assert out.count("– tracking") == 2
    assert main(["trackplot", npz, "--channel", "11", "--save", str(tmp_path / "k.png")]) == 0
    assert (tmp_path / "k.png").stat().st_size > 10000


def test_nav(tmp_path, capsys):
    path = str(tmp_path / "nav.bin")
    assert main(["synth", path, "--duration", "10.5", "--fs", "2e6", "--seed", "8",
                 "--tow", "300626", "--sat", "4:1200:100:44", "--sat", "11:-2500:700.5:42"]) == 0
    sz = json.loads(open(path + ".json", encoding="utf-8").read())
    assert sz["satellites"][0]["nav_tow_s"] == 300626.0
    js = str(tmp_path / "nav.json")
    assert main(["nav", path, "--fs", "2e6", "--processes", "1", "--json", js,
                 "--save", str(tmp_path / "nav.png")]) == 0
    out = capsys.readouterr().out
    assert out.count("week ok; transmit time ok") == 2
    assert "2026-12-09 11:30:30 GPS" in out
    d = json.loads(open(js, encoding="utf-8").read())
    for k in d["channels"]:
        sf1 = [sf for sf in k["subframes"] if sf["id"] == 1]
        assert sf1 and all(sf1[0]["parity"]) and k["week"] == 2448
        assert sf1[0]["fields"]["week_10bit"] == 2448 % 1024
    assert (tmp_path / "nav.png").stat().st_size > 10000


def test_gaps_takes_the_sample_rate_from_the_recording(tmp_path, capsys):
    """'gnsslab gaps FILE' of a 'gnsslab record' file at 8 MS/s without --fs:
    the rate comes from NAME.rec.json (it used to search at 4 MS/s and find nothing)."""
    import numpy as np
    from gnsslab.iq import write_iq
    path = str(tmp_path / "r.bin")
    rng = np.random.default_rng(1)
    write_iq(path, (rng.normal(0, 20, 8000000) + 1j * rng.normal(0, 20, 8000000))
             .astype(np.complex64), "int8")
    with open(path + ".rec.json", "w") as fh:
        json.dump({"fs": 8e6, "fc": 1575.42e6, "overruns": []}, fh)
    main(["gaps", path])
    out = capsys.readouterr().out
    assert "sample rate 8 MS/s taken from" in out and "over 1 s" in out
