"""Create or remove a desktop shortcut for the GNSS-Lab user interface.

  python -m gnsslab.desktop            shortcut on the desktop (+ start menu/applications)
  python -m gnsslab.desktop --remove   remove it again

macOS   : GNSS-Lab.app on the desktop (small app bundle that starts the interface)
Linux   : gnsslab.desktop in the application menu and on the desktop
Windows : GNSS-Lab.lnk on the desktop and in the start menu (via PowerShell)

The shortcut always starts the Python interpreter that runs this script –
that is, the one of the virtual environment of the install script.
"""

from __future__ import annotations

import argparse
import os
import plistlib
import shutil
import stat
import subprocess
import sys
from pathlib import Path

from . import __version__

RESOURCES = Path(__file__).resolve().parent / "resources"
NAME = "GNSS-Lab"
OLD_NAME = "GPS-Lab"            # former name: its shortcuts are replaced


def desktop_dir() -> Path:
    """Path of the desktop (honours xdg-user-dirs, or OneDrive on Windows)."""
    if sys.platform.startswith("win"):
        try:
            out = subprocess.run(
                ["powershell", "-NoProfile", "-Command",
                 "[Environment]::GetFolderPath('Desktop')"],
                capture_output=True, text=True, timeout=20, check=True).stdout.strip()
            if out:
                return Path(out)
        except (OSError, subprocess.SubprocessError):
            pass
    elif sys.platform.startswith("linux"):
        try:
            out = subprocess.run(["xdg-user-dir", "DESKTOP"], capture_output=True, text=True,
                                 timeout=10).stdout.strip()
            if out and Path(out) != Path.home():
                return Path(out)
        except (OSError, subprocess.SubprocessError):
            pass
    return Path.home() / "Desktop"


def python_gui() -> Path:
    """Interpreter for starting without a console window (Windows: pythonw.exe)."""
    exe = Path(sys.executable)
    if sys.platform.startswith("win"):
        w = exe.with_name("pythonw.exe")
        if w.exists():
            return w
    return exe


# ---------------------------------------------------------------- macOS

def macos_app(target_dir: Path, python: Path) -> Path:
    """Creates a minimal app bundle that starts the user interface."""
    app = target_dir / f"{NAME}.app"
    if app.exists():
        shutil.rmtree(app)
    (app / "Contents" / "MacOS").mkdir(parents=True)
    (app / "Contents" / "Resources").mkdir(parents=True)
    launcher = app / "Contents" / "MacOS" / NAME
    launcher.write_text(
        "#!/bin/bash\n"
        "# Starts the GNSS-Lab user interface (created by gnsslab.desktop)\n"
        f'exec "{python}" -m gnsslab.gui "$@"\n', encoding="utf-8")
    launcher.chmod(launcher.stat().st_mode | stat.S_IXUSR | stat.S_IXGRP | stat.S_IXOTH)
    icns = RESOURCES / "gnsslab.icns"
    if icns.exists():
        shutil.copy(icns, app / "Contents" / "Resources" / "gnsslab.icns")
    info = {
        "CFBundleName": NAME, "CFBundleDisplayName": NAME,
        "CFBundleIdentifier": "io.j-lab.gnsslab",
        "CFBundleExecutable": NAME, "CFBundleIconFile": "gnsslab",
        "CFBundlePackageType": "APPL", "CFBundleShortVersionString": __version__,
        "CFBundleVersion": __version__, "LSMinimumSystemVersion": "11.0",
        "NSHighResolutionCapable": True,
        "LSApplicationCategoryType": "public.app-category.education",
    }
    with open(app / "Contents" / "Info.plist", "wb") as fh:
        plistlib.dump(info, fh)
    return app


# ---------------------------------------------------------------- Linux

def linux_desktop_entry(python: Path) -> str:
    return (
        "[Desktop Entry]\n"
        "Type=Application\n"
        f"Name={NAME}\n"
        "Comment=GNSS software receiver (GPS, Galileo) for HackRF recordings\n"
        f'Exec="{python}" -m gnsslab.gui %f\n'
        f"Icon={RESOURCES / 'gnsslab.png'}\n"
        "Terminal=false\n"
        "Categories=Science;Education;HamRadio;\n"
        "StartupWMClass=GNSS-Lab\n")


def linux_install(python: Path, desktop: Path, menu: Path) -> list:
    content = linux_desktop_entry(python)
    created = []
    for folder in (menu, desktop):
        try:
            folder.mkdir(parents=True, exist_ok=True)
        except OSError:
            continue
        f = folder / "gnsslab.desktop"
        f.write_text(content, encoding="utf-8")
        f.chmod(f.stat().st_mode | stat.S_IXUSR)
        created.append(f)
    # GNOME: mark the launcher on the desktop as trusted
    if shutil.which("gio") and (desktop / "gnsslab.desktop").exists():
        subprocess.run(["gio", "set", str(desktop / "gnsslab.desktop"), "metadata::trusted", "true"],
                       capture_output=True)
    return created


# ---------------------------------------------------------------- Windows

def windows_shortcut(lnk: Path, python: Path) -> None:
    ico = RESOURCES / "gnsslab.ico"
    workdir = Path(__file__).resolve().parent.parent
    script = (
        "$s = (New-Object -ComObject WScript.Shell).CreateShortcut($env:GNSSLAB_LNK);"
        "$s.TargetPath = $env:GNSSLAB_PY;"
        "$s.Arguments = '-m gnsslab.gui';"
        "$s.WorkingDirectory = $env:GNSSLAB_DIR;"
        "$s.IconLocation = $env:GNSSLAB_ICO;"
        "$s.Description = 'GNSS-Lab – GNSS software receiver';"
        "$s.Save()")
    env = dict(os.environ, GNSSLAB_LNK=str(lnk), GNSSLAB_PY=str(python),
               GNSSLAB_DIR=str(workdir), GNSSLAB_ICO=str(ico))
    subprocess.run(["powershell", "-NoProfile", "-ExecutionPolicy", "Bypass", "-Command", script],
                   check=True, env=env, timeout=60)


def windows_start_menu() -> Path:
    return Path(os.environ.get("APPDATA", Path.home())) / "Microsoft" / "Windows" / "Start Menu" / "Programs"


# ---------------------------------------------------------------- procedure

def remove_old() -> list:
    """Shortcuts of the former name GPS-Lab (they start a module that no longer exists)."""
    return remove((OLD_NAME,), ("gpslab",))


def install(desktop: bool = True) -> list:
    py = python_gui()
    targets = []
    if sys.platform == "darwin":
        folders = [desktop_dir()] if desktop else []
        folders.append(Path.home() / "Applications")
        for o in folders:
            o.mkdir(parents=True, exist_ok=True)
            targets.append(macos_app(o, py))
    elif sys.platform.startswith("win"):
        places = [windows_start_menu()] + ([desktop_dir()] if desktop else [])
        for o in places:
            o.mkdir(parents=True, exist_ok=True)
            lnk = o / f"{NAME}.lnk"
            windows_shortcut(lnk, py)
            targets.append(lnk)
    else:
        menu = Path(os.environ.get("XDG_DATA_HOME", Path.home() / ".local" / "share")) / "applications"
        targets = linux_install(py, desktop_dir() if desktop else menu, menu)
    return targets


def remove(names=(NAME,), linux_names=("gnsslab",)) -> list:
    candidates = []
    for name in names:
        candidates += [desktop_dir() / f"{name}.app", Path.home() / "Applications" / f"{name}.app",
                       desktop_dir() / f"{name}.lnk", windows_start_menu() / f"{name}.lnk"]
    for lname in linux_names:
        candidates += [desktop_dir() / f"{lname}.desktop",
                       Path(os.environ.get("XDG_DATA_HOME", Path.home() / ".local" / "share"))
                       / "applications" / f"{lname}.desktop"]
    removed = []
    for k in candidates:
        if k.is_dir() and k.suffix == ".app":
            shutil.rmtree(k)
            removed.append(k)
        elif k.is_file():
            k.unlink()
            removed.append(k)
    return removed


def main(argv=None):
    ap = argparse.ArgumentParser(prog="python -m gnsslab.desktop",
                                 description="Create a shortcut for the GNSS-Lab user interface")
    ap.add_argument("--remove", action="store_true", help="remove the shortcuts again")
    ap.add_argument("--no-desktop", action="store_true",
                    help="only applications/start menu/application menu, not on the desktop")
    args = ap.parse_args(argv)
    if args.remove:
        removed = remove() + remove_old()
        print("Removed:" if removed else "No shortcuts found.")
        for w in removed:
            print(f"  {w}")
        return 0
    for w in remove_old():
        print(f"Removed old shortcut: {w}")
    for z in install(desktop=not args.no_desktop):
        print(f"Created: {z}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
