#!/usr/bin/env bash
# GPS-Lab installieren (macOS und Linux)
#
# Voraussetzung: Python 3.9 oder neuer (python3). Das Skript legt im
# Projektordner eine virtuelle Umgebung .venv an, installiert GPS-Lab mit
# Oberfläche und erstellt eine Verknüpfung auf dem Schreibtisch.
#
#   ./installieren.sh                 alles installieren
#   ./installieren.sh --ohne-gui      nur Kommandozeile (ohne Qt)
#   ./installieren.sh --kein-desktop  keine Verknüpfung auf dem Schreibtisch
set -euo pipefail
cd "$(dirname "$0")"

GUI=1
DESKTOP_ARG=""
for a in "$@"; do
  case "$a" in
    --ohne-gui) GUI=0 ;;
    --kein-desktop) DESKTOP_ARG="--kein-desktop" ;;
    *) echo "Unbekannte Option: $a"; exit 1 ;;
  esac
done

PY="${PYTHON:-}"
if [ -z "$PY" ]; then
  for k in python3.13 python3.12 python3.11 python3.14 python3.10 python3; do
    if command -v "$k" >/dev/null 2>&1; then PY="$k"; break; fi
  done
fi
if [ -z "$PY" ]; then
  echo "Python 3 nicht gefunden. Bitte installieren (macOS: brew install python, "
  echo "Debian/Ubuntu: sudo apt install python3 python3-venv) und erneut starten."
  exit 1
fi
if ! "$PY" -c 'import sys; sys.exit(0 if sys.version_info >= (3, 9) else 1)'; then
  echo "$("$PY" --version) ist zu alt – benötigt wird Python 3.9 oder neuer."
  exit 1
fi
echo "Verwende $("$PY" --version) ($(command -v "$PY"))"

if [ ! -x .venv/bin/python ]; then
  echo "Lege virtuelle Umgebung .venv an …"
  if ! "$PY" -m venv .venv; then
    echo "venv fehlt – unter Debian/Ubuntu: sudo apt install python3-venv"
    exit 1
  fi
fi
.venv/bin/python -m pip install --upgrade pip >/dev/null
if [ "$GUI" = 1 ]; then
  echo "Installiere GPS-Lab mit Oberfläche (NumPy, SciPy, matplotlib, PySide6, pyqtgraph) …"
  .venv/bin/python -m pip install -e ".[gui]"
else
  echo "Installiere GPS-Lab (nur Kommandozeile) …"
  .venv/bin/python -m pip install -e ".[plot,schnell]"
fi

if [ "$GUI" = 1 ]; then
  .venv/bin/python -m gpslab.desktop $DESKTOP_ARG
  if [ "$(uname)" = "Linux" ]; then
    echo
    echo "Hinweis Linux: Startet die Oberfläche nicht (Fehler zu 'xcb'), fehlen Systembibliotheken,"
    echo "z. B. Debian/Ubuntu: sudo apt install libxcb-cursor0 libxkbcommon-x11-0"
  fi
fi

chmod +x start.sh 2>/dev/null || true
echo
echo "Fertig. Start der Oberfläche:  ./start.sh   (oder Symbol 'GPS-Lab' auf dem Schreibtisch)"
echo "Kommandozeile:                 .venv/bin/gpslab --help"
