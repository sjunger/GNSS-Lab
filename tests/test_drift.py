"""Stored receiver clock drift as start value of the frequency offset (GUI and CLI)."""

import json

import pytest

from gnsslab import drift
from gnsslab.cli import main
from gnsslab.constants import F_L1


def test_store_and_load(tmp_path):
    path = str(tmp_path / "d.json")
    assert drift.load(path) is None and drift.start_offset(path) == {}
    assert drift.store(0.351, "live", path)
    assert not drift.store(0.353, "live", path)              # small change, same origin
    assert drift.store(0.353, "rec.bin", path)               # other origin: written
    assert not drift.store(None, "x", path) and not drift.store(float("nan"), "x", path)
    k = drift.start_offset(path)
    assert k["offset_hz"] == pytest.approx(-0.353e-6 * F_L1) and k["offset_prior"]
    assert "(rec.bin)" in k["offset_source"]
    with open(path, "w", encoding="utf-8") as fh:
        fh.write("not json")
    assert drift.load(path) is None and drift.start_offset(path) == {}


def test_default_path_from_environment(tmp_path):
    assert drift.default_path() == str(tmp_path / "drift.json")      # tests/conftest.py


def test_cli_search_starts_from_stored_drift(tmp_path, capsys):
    path = str(tmp_path / "syn.bin")
    assert main(["synth", path, "--duration", "0.6", "--seed", "3", "--ppm", "1",
                 "--sat", "4:1200:100:47", "--sat", "11:-2500:700.5:46",
                 "--sat", "22:300:20:45"]) == 0
    capsys.readouterr()
    # measured drift of the same crystal (here: the simulated +1 ppm)
    drift.store(1.0, "live")
    assert main(["track", path, "--duration", "0.2", "--refine", "0", "--long-ms", "0",
                 "--processes", "1"]) == 0
    out = capsys.readouterr().out
    assert "taken over from the clock drift +1.000 ppm" in out
    # another receiver: the stored value does not fit and the search estimates its own
    drift.store(20.0, "other HackRF")
    assert main(["track", path, "--duration", "0.2", "--refine", "0", "--long-ms", "0",
                 "--processes", "1"]) == 0
    out = capsys.readouterr().out
    assert "does not fit the detections" in out
    assert main(["track", path, "--duration", "0.2", "--refine", "0", "--long-ms", "0",
                 "--processes", "1", "--no-stored-drift"]) == 0
    out = capsys.readouterr().out
    assert "stored" not in out and "taken over" not in out


def test_cli_does_not_store_synthetic_drift(tmp_path, capsys):
    import argparse
    from gnsslab.cli import _store_drift
    syn = tmp_path / "syn.bin"
    syn.write_bytes(b"\0" * 8)
    (tmp_path / "syn.bin.json").write_text(json.dumps({"fs": 4e6}))
    args = argparse.Namespace(no_stored_drift=False)
    _store_drift(0.4, str(syn), args)
    assert drift.load() is None
    rec = tmp_path / "rec.bin"
    rec.write_bytes(b"\0" * 8)
    _store_drift(0.4, str(rec), argparse.Namespace(no_stored_drift=True))
    assert drift.load() is None
    _store_drift(0.4, str(rec), args)
    assert drift.load()["origin"] == "rec.bin"
    assert "stored as start value" in capsys.readouterr().out



def test_drift_not_stored_from_weak_geometry(tmp_path, capsys):
    """Live test 10 December 2026: a 3-satellite fix (PDOP ∞) stored a wrong drift."""
    import argparse
    from gnsslab import gui
    from gnsslab.cli import _store_drift
    rec = tmp_path / "rec.bin"
    rec.write_bytes(b"\0" * 8)
    args = argparse.Namespace(no_stored_drift=False)
    weak = {"clock_drift_ppm": 0.372, "dop": {"pdop": float("inf")}, "residuals_rms_m": 4.0}
    _store_drift(0.372, str(rec), args, weak)
    gui.store_drift(0.372, "live", weak)
    assert drift.load() is None
    assert "not stored: geometry too weak" in capsys.readouterr().out
    good = dict(weak, dop={"pdop": 2.5})
    _store_drift(0.349, str(rec), args, good)
    assert drift.load()["drift_ppm"] == 0.349
