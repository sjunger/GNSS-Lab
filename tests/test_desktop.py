"""Tests der Verknüpfungs-Erzeugung (ohne den echten Schreibtisch zu verändern)."""

import plistlib
from pathlib import Path

from gpslab import desktop


def test_macos_app_bundle(tmp_path):
    app = desktop.macos_app(tmp_path, Path("/pfad/zu/python"))
    assert app.name == "GPS-Lab.app"
    start = app / "Contents" / "MacOS" / "GPS-Lab"
    assert '"/pfad/zu/python" -m gpslab.gui' in start.read_text()
    assert start.stat().st_mode & 0o111
    info = plistlib.loads((app / "Contents" / "Info.plist").read_bytes())
    assert info["CFBundleExecutable"] == "GPS-Lab" and info["CFBundleIconFile"] == "gpslab"
    assert (app / "Contents" / "Resources" / "gpslab.icns").exists()
    # erneutes Anlegen überschreibt sauber
    desktop.macos_app(tmp_path, Path("/anderes/python"))
    assert "/anderes/python" in start.read_text()


def test_linux_desktop_eintrag(tmp_path):
    erstellt = desktop.linux_installieren(Path("/venv/bin/python"), tmp_path / "Desktop",
                                          tmp_path / "apps")
    assert len(erstellt) == 2
    text = erstellt[0].read_text()
    assert "Exec=\"/venv/bin/python\" -m gpslab.gui %f" in text
    assert "Icon=" in text and text.startswith("[Desktop Entry]")
    assert Path(text.split("Icon=")[1].splitlines()[0]).exists()


def test_ressourcen_vorhanden():
    for name in ("gpslab.png", "gpslab.ico", "gpslab.icns"):
        assert (desktop.RESSOURCEN / name).stat().st_size > 1000
