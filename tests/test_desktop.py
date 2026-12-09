"""Tests of the shortcut creation (without touching the real desktop)."""

import plistlib
from pathlib import Path

from gnsslab import desktop


def test_macos_app_bundle(tmp_path):
    app = desktop.macos_app(tmp_path, Path("/path/to/python"))
    assert app.name == "GNSS-Lab.app"
    launcher = app / "Contents" / "MacOS" / "GNSS-Lab"
    assert '"/path/to/python" -m gnsslab.gui' in launcher.read_text()
    assert launcher.stat().st_mode & 0o111
    info = plistlib.loads((app / "Contents" / "Info.plist").read_bytes())
    assert info["CFBundleExecutable"] == "GNSS-Lab" and info["CFBundleIconFile"] == "gnsslab"
    assert (app / "Contents" / "Resources" / "gnsslab.icns").exists()
    # creating it again overwrites cleanly
    desktop.macos_app(tmp_path, Path("/other/python"))
    assert "/other/python" in launcher.read_text()


def test_linux_desktop_entry(tmp_path):
    created = desktop.linux_install(Path("/venv/bin/python"), tmp_path / "Desktop",
                                    tmp_path / "apps")
    assert len(created) == 2
    text = created[0].read_text()
    assert "Exec=\"/venv/bin/python\" -m gnsslab.gui %f" in text
    assert "Icon=" in text and text.startswith("[Desktop Entry]")
    assert Path(text.split("Icon=")[1].splitlines()[0]).exists()


def test_resources_present():
    for name in ("gnsslab.png", "gnsslab.ico", "gnsslab.icns"):
        assert (desktop.RESOURCES / name).stat().st_size > 1000


def test_old_shortcuts_replaced(tmp_path, monkeypatch):
    """Shortcuts of the former name GPS-Lab are removed, the new ones stay."""
    monkeypatch.setattr(desktop, "desktop_dir", lambda: tmp_path / "Desktop")
    monkeypatch.setattr(desktop.Path, "home", staticmethod(lambda: tmp_path))
    monkeypatch.setenv("XDG_DATA_HOME", str(tmp_path / "share"))
    (tmp_path / "Desktop" / "GPS-Lab.app" / "Contents").mkdir(parents=True)
    (tmp_path / "Applications" / "GPS-Lab.app").mkdir(parents=True)
    (tmp_path / "share" / "applications").mkdir(parents=True)
    (tmp_path / "share" / "applications" / "gpslab.desktop").write_text("[Desktop Entry]\n")
    new = desktop.macos_app(tmp_path / "Desktop", Path("/py"))
    removed = desktop.remove_old()
    assert len(removed) == 3 and all("GPS-Lab" in str(r) or "gpslab" in str(r) for r in removed)
    assert new.exists() and not (tmp_path / "Desktop" / "GPS-Lab.app").exists()
