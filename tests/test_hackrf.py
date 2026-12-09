"""Aufnahme über hackrf_transfer: nur Empfang, Befehlsaufbau, Statuszeilen, Oberfläche.

Die Tests brauchen keinen HackRF: Für die Oberfläche ersetzt ein kleines
Skript namens hackrf_transfer das echte Programm und schreibt Rauschen.
"""

import os
import stat
import sys
import time

import pytest

from gpslab import hackrf


def test_befehl_nur_empfang():
    par = hackrf.AufnahmeParameter(dauer=60, fs=4e6, lna=32, vga=30)
    b = hackrf.befehl("/x/gps.bin", par)
    assert b[0] == "hackrf_transfer"
    assert b[b.index("-r") + 1] == "/x/gps.bin"
    assert b[b.index("-n") + 1] == "240000000"
    assert b[b.index("-f") + 1] == "1575420000"
    assert b[b.index("-p") + 1] == "1" and b[b.index("-a") + 1] == "0"
    assert not hackrf.SENDE_OPTIONEN.intersection(b)
    assert par.bytes == 480_000_000


@pytest.mark.parametrize("option", ["-t", "-c", "-x", "-R"])
def test_sendeoptionen_verboten(option):
    b = hackrf.befehl("/x/gps.bin", hackrf.AufnahmeParameter(dauer=1))
    with pytest.raises(hackrf.SendeVerbot):
        hackrf.pruefe_nur_empfang(b + [option, "1"])


def test_andere_befehle_verboten():
    with pytest.raises(hackrf.SendeVerbot):
        hackrf.pruefe_nur_empfang(["rm", "-r", "/"])
    with pytest.raises(hackrf.SendeVerbot):
        hackrf.pruefe_nur_empfang(["hackrf_transfer", "-f", "1575420000"])     # kein -r
    hackrf.pruefe_nur_empfang(["C:\\hackrf\\hackrf_transfer.exe", "-r", "a.bin"])


@pytest.mark.parametrize("feld,wert", [("lna", 30), ("vga", 63), ("fs", 1e6), ("dauer", 0)])
def test_ungueltige_werte(feld, wert):
    par = hackrf.AufnahmeParameter(**{feld: wert})
    with pytest.raises(ValueError):
        hackrf.befehl("/x/a.bin", par)


def test_statuszeilen():
    w = hackrf.werte_aus_zeile(" 7.9 MB / 1.003 sec =  7.8 MB/second, average power -31.8 dBfs")
    assert w == {"dbfs": -31.8, "mb": 7.9}
    w = hackrf.werte_aus_zeile("7.9 MiB / 1.000 sec = 7.9 MiB/second, average power -5 dBfs, "
                               "0 bytes free in buffer, 3 overflows, 0 dropped")
    assert w["dbfs"] == -5.0 and w["ueberlaeufe"] == 3
    assert hackrf.werte_aus_zeile("call hackrf_set_freq(1575420000 Hz)") == {}


ERSATZ = r'''#!{python}
# Ersatz für hackrf_transfer in Tests: schreibt Rauschen, sendet nichts.
import sys, time, numpy as np
a = sys.argv[1:]
assert "-t" not in a
pfad = a[a.index("-r") + 1]
n = int(a[a.index("-n") + 1])
fs = int(a[a.index("-s") + 1])
print("call hackrf_set_sample_rate(%d Hz)" % fs, flush=True)
rng = np.random.default_rng(1)
with open(pfad, "wb") as f:
    rest = n
    while rest > 0:
        k = min(rest, fs // 4)
        f.write((rng.standard_normal(2 * k) * 3).astype(np.int8).tobytes())
        f.flush()
        rest -= k
        print(" %.1f MB / 0.250 sec = 8.0 MB/second, average power -33.0 dBfs" % (2 * k / 1e6),
              flush=True)
        time.sleep(0.05)
print("exit", flush=True)
'''


@pytest.fixture
def ersatzprogramm(tmp_path):
    p = tmp_path / "bin" / "hackrf_transfer"
    p.parent.mkdir()
    p.write_text(ERSATZ.replace("{python}", sys.executable))
    p.chmod(p.stat().st_mode | stat.S_IXUSR)
    return str(p)


@pytest.mark.skipif(sys.platform.startswith("win"), reason="Ersatzskript braucht ein Unix-Shebang")
def test_oberflaeche_aufnahme(tmp_path, ersatzprogramm):
    pytest.importorskip("PySide6")
    pytest.importorskip("pyqtgraph")
    os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
    from PySide6 import QtCore, QtWidgets
    app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    from gpslab.gui import Hauptfenster
    einst = QtCore.QSettings(str(tmp_path / "t.ini"), QtCore.QSettings.IniFormat)
    w = Hauptfenster(einst)
    r = w.aufnahme_reiter
    r.a_dauer.setValue(1)
    w.fs.setValue(2.0)
    ziel = str(tmp_path / "rec.bin")
    r.starte_aufnahme(ziel, r.aufnahme_parameter(), ersatzprogramm)
    t = time.time()
    while (r.proc is not None or w.arbeiter) and time.time() - t < 30:
        app.processEvents()
        time.sleep(0.01)
    for _ in range(10):
        app.processEvents()
    assert os.path.getsize(ziel) == 2 * 2_000_000
    assert r.a_pegel and r.a_pegel[-1] == -33.0
    assert r.a_status.text().startswith("Fertig")
    assert w.datei.text() == ziel                  # Datei übernommen und analysiert
    assert "dBFS" in w.aufnahme_reiter.text.text()
    assert einst.value("aufnahme/dauer") in (1, 1.0, "1", "1.0")
    w.close()


def test_programm_ohne_path(monkeypatch, ersatzprogramm):
    """Start per Desktop-Symbol: PATH ohne Homebrew – Suche an den üblichen Orten."""
    monkeypatch.setenv("PATH", "/usr/bin:/bin")
    ordner = os.path.dirname(ersatzprogramm)
    assert hackrf.finde_programm([ordner]) == ersatzprogramm
