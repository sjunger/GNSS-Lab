"""Desktop-Verknüpfung für die GPS-Lab-Oberfläche anlegen oder entfernen.

  python -m gpslab.desktop              Verknüpfung auf dem Schreibtisch (+ Startmenü/Programme)
  python -m gpslab.desktop --entfernen  wieder entfernen

macOS   : GPS-Lab.app auf dem Schreibtisch (kleines App-Bundle, startet die Oberfläche)
Linux   : gpslab.desktop im Anwendungsmenü und auf dem Schreibtisch
Windows : GPS-Lab.lnk auf dem Desktop und im Startmenü (über PowerShell)

Gestartet wird immer der Python-Interpreter, mit dem dieses Skript läuft –
also der der virtuellen Umgebung des Installationsskripts.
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

RESSOURCEN = Path(__file__).resolve().parent / "ressourcen"
NAME = "GPS-Lab"


def schreibtisch() -> Path:
    """Pfad des Schreibtischs (berücksichtigt xdg-user-dirs bzw. OneDrive unter Windows)."""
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
    """Interpreter für den Start ohne Konsolenfenster (Windows: pythonw.exe)."""
    exe = Path(sys.executable)
    if sys.platform.startswith("win"):
        w = exe.with_name("pythonw.exe")
        if w.exists():
            return w
    return exe


# ---------------------------------------------------------------- macOS

def macos_app(ziel_ordner: Path, python: Path) -> Path:
    """Erzeugt ein minimales App-Bundle, das die Oberfläche startet."""
    app = ziel_ordner / f"{NAME}.app"
    if app.exists():
        shutil.rmtree(app)
    (app / "Contents" / "MacOS").mkdir(parents=True)
    (app / "Contents" / "Resources").mkdir(parents=True)
    start = app / "Contents" / "MacOS" / NAME
    start.write_text(
        "#!/bin/bash\n"
        "# Startet die GPS-Lab-Oberfläche (erzeugt von gpslab.desktop)\n"
        f'exec "{python}" -m gpslab.gui "$@"\n', encoding="utf-8")
    start.chmod(start.stat().st_mode | stat.S_IXUSR | stat.S_IXGRP | stat.S_IXOTH)
    icns = RESSOURCEN / "gpslab.icns"
    if icns.exists():
        shutil.copy(icns, app / "Contents" / "Resources" / "gpslab.icns")
    info = {
        "CFBundleName": NAME, "CFBundleDisplayName": NAME,
        "CFBundleIdentifier": "io.j-lab.gpslab",
        "CFBundleExecutable": NAME, "CFBundleIconFile": "gpslab",
        "CFBundlePackageType": "APPL", "CFBundleShortVersionString": __version__,
        "CFBundleVersion": __version__, "LSMinimumSystemVersion": "11.0",
        "NSHighResolutionCapable": True,
        "LSApplicationCategoryType": "public.app-category.education",
    }
    with open(app / "Contents" / "Info.plist", "wb") as fh:
        plistlib.dump(info, fh)
    return app


# ---------------------------------------------------------------- Linux

def linux_desktop_eintrag(python: Path) -> str:
    return (
        "[Desktop Entry]\n"
        "Type=Application\n"
        f"Name={NAME}\n"
        "Comment=GPS-Empfänger in Software für HackRF-Aufnahmen\n"
        f'Exec="{python}" -m gpslab.gui %f\n'
        f"Icon={RESSOURCEN / 'gpslab.png'}\n"
        "Terminal=false\n"
        "Categories=Science;Education;HamRadio;\n"
        "StartupWMClass=GPS-Lab\n")


def linux_installieren(python: Path, desktop: Path, menue: Path) -> list:
    inhalt = linux_desktop_eintrag(python)
    erstellt = []
    for ordner in (menue, desktop):
        try:
            ordner.mkdir(parents=True, exist_ok=True)
        except OSError:
            continue
        f = ordner / "gpslab.desktop"
        f.write_text(inhalt, encoding="utf-8")
        f.chmod(f.stat().st_mode | stat.S_IXUSR)
        erstellt.append(f)
    # GNOME: Starter auf dem Schreibtisch als vertrauenswürdig markieren
    if shutil.which("gio") and (desktop / "gpslab.desktop").exists():
        subprocess.run(["gio", "set", str(desktop / "gpslab.desktop"), "metadata::trusted", "true"],
                       capture_output=True)
    return erstellt


# ---------------------------------------------------------------- Windows

def windows_verknuepfung(lnk: Path, python: Path) -> None:
    ico = RESSOURCEN / "gpslab.ico"
    arbeitsordner = Path(__file__).resolve().parent.parent
    befehl = (
        "$s = (New-Object -ComObject WScript.Shell).CreateShortcut($env:GPSLAB_LNK);"
        "$s.TargetPath = $env:GPSLAB_PY;"
        "$s.Arguments = '-m gpslab.gui';"
        "$s.WorkingDirectory = $env:GPSLAB_DIR;"
        "$s.IconLocation = $env:GPSLAB_ICO;"
        "$s.Description = 'GPS-Lab – GPS-Empfänger in Software';"
        "$s.Save()")
    env = dict(os.environ, GPSLAB_LNK=str(lnk), GPSLAB_PY=str(python),
               GPSLAB_DIR=str(arbeitsordner), GPSLAB_ICO=str(ico))
    subprocess.run(["powershell", "-NoProfile", "-ExecutionPolicy", "Bypass", "-Command", befehl],
                   check=True, env=env, timeout=60)


def windows_startmenue() -> Path:
    return Path(os.environ.get("APPDATA", Path.home())) / "Microsoft" / "Windows" / "Start Menu" / "Programs"


# ---------------------------------------------------------------- Ablauf

def installieren(desktop: bool = True) -> list:
    py = python_gui()
    ziele = []
    if sys.platform == "darwin":
        ordner = [schreibtisch()] if desktop else []
        ordner.append(Path.home() / "Applications")
        for o in ordner:
            o.mkdir(parents=True, exist_ok=True)
            ziele.append(macos_app(o, py))
    elif sys.platform.startswith("win"):
        orte = [windows_startmenue()] + ([schreibtisch()] if desktop else [])
        for o in orte:
            o.mkdir(parents=True, exist_ok=True)
            lnk = o / f"{NAME}.lnk"
            windows_verknuepfung(lnk, py)
            ziele.append(lnk)
    else:
        menue = Path(os.environ.get("XDG_DATA_HOME", Path.home() / ".local" / "share")) / "applications"
        ziele = linux_installieren(py, schreibtisch() if desktop else menue, menue)
    return ziele


def entfernen() -> list:
    kandidaten = [
        schreibtisch() / f"{NAME}.app", Path.home() / "Applications" / f"{NAME}.app",
        schreibtisch() / f"{NAME}.lnk", windows_startmenue() / f"{NAME}.lnk",
        schreibtisch() / "gpslab.desktop",
        Path(os.environ.get("XDG_DATA_HOME", Path.home() / ".local" / "share"))
        / "applications" / "gpslab.desktop",
    ]
    weg = []
    for k in kandidaten:
        if k.is_dir() and k.suffix == ".app":
            shutil.rmtree(k)
            weg.append(k)
        elif k.is_file():
            k.unlink()
            weg.append(k)
    return weg


def main(argv=None):
    ap = argparse.ArgumentParser(prog="python -m gpslab.desktop",
                                 description="Verknüpfung für die GPS-Lab-Oberfläche anlegen")
    ap.add_argument("--entfernen", action="store_true", help="Verknüpfungen wieder entfernen")
    ap.add_argument("--kein-desktop", action="store_true",
                    help="nur Programme/Startmenü/Anwendungsmenü, nicht auf den Schreibtisch")
    args = ap.parse_args(argv)
    if args.entfernen:
        weg = entfernen()
        print("Entfernt:" if weg else "Keine Verknüpfungen gefunden.")
        for w in weg:
            print(f"  {w}")
        return 0
    for z in installieren(desktop=not args.kein_desktop):
        print(f"Angelegt: {z}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
