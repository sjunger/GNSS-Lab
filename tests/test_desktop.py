"""Tests of the shortcut creation (without touching the real desktop)."""

import plistlib
from pathlib import Path

from gpslab import desktop


def test_macos_app_bundle(tmp_path):
    app = desktop.macos_app(tmp_path, Path("/path/to/python"))
    assert app.name == "GPS-Lab.app"
    launcher = app / "Contents" / "MacOS" / "GPS-Lab"
    assert '"/path/to/python" -m gpslab.gui' in launcher.read_text()
    assert launcher.stat().st_mode & 0o111
    info = plistlib.loads((app / "Contents" / "Info.plist").read_bytes())
    assert info["CFBundleExecutable"] == "GPS-Lab" and info["CFBundleIconFile"] == "gpslab"
    assert (app / "Contents" / "Resources" / "gpslab.icns").exists()
    # creating it again overwrites cleanly
    desktop.macos_app(tmp_path, Path("/other/python"))
    assert "/other/python" in launcher.read_text()


def test_linux_desktop_entry(tmp_path):
    created = desktop.linux_install(Path("/venv/bin/python"), tmp_path / "Desktop",
                                    tmp_path / "apps")
    assert len(created) == 2
    text = created[0].read_text()
    assert "Exec=\"/venv/bin/python\" -m gpslab.gui %f" in text
    assert "Icon=" in text and text.startswith("[Desktop Entry]")
    assert Path(text.split("Icon=")[1].splitlines()[0]).exists()


def test_resources_present():
    for name in ("gpslab.png", "gpslab.ico", "gpslab.icns"):
        assert (desktop.RESOURCES / name).stat().st_size > 1000
