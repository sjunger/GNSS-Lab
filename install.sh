#!/usr/bin/env bash
# Install GNSS-Lab (macOS and Linux)
#
# Requirement: Python 3.9 or newer (python3). The script creates a virtual
# environment .venv in the project folder, installs GNSS-Lab with the user
# interface and creates a shortcut on the desktop.
#
#   ./install.sh                 install everything
#   ./install.sh --no-gui        command line only (without Qt)
#   ./install.sh --no-desktop    no shortcut on the desktop
set -euo pipefail
cd "$(dirname "$0")"

GUI=1
DESKTOP_ARG=""
for a in "$@"; do
  case "$a" in
    --no-gui) GUI=0 ;;
    --no-desktop) DESKTOP_ARG="--no-desktop" ;;
    *) echo "Unknown option: $a"; exit 1 ;;
  esac
done

PY="${PYTHON:-}"
if [ -z "$PY" ]; then
  for k in python3.13 python3.12 python3.11 python3.14 python3.10 python3; do
    if command -v "$k" >/dev/null 2>&1; then PY="$k"; break; fi
  done
fi
if [ -z "$PY" ]; then
  echo "Python 3 not found. Please install it (macOS: brew install python, "
  echo "Debian/Ubuntu: sudo apt install python3 python3-venv) and start again."
  exit 1
fi
if ! "$PY" -c 'import sys; sys.exit(0 if sys.version_info >= (3, 9) else 1)'; then
  echo "$("$PY" --version) is too old – Python 3.9 or newer is required."
  exit 1
fi
echo "Using $("$PY" --version) ($(command -v "$PY"))"

if [ ! -x .venv/bin/python ]; then
  echo "Creating virtual environment .venv …"
  if ! "$PY" -m venv .venv; then
    echo "venv is missing – on Debian/Ubuntu: sudo apt install python3-venv"
    exit 1
  fi
fi
.venv/bin/python -m pip install --upgrade pip >/dev/null
if [ "$GUI" = 1 ]; then
  echo "Installing GNSS-Lab with user interface (NumPy, SciPy, matplotlib, PySide6, pyqtgraph) …"
  .venv/bin/python -m pip install -e ".[gui]"
else
  echo "Installing GNSS-Lab (command line only) …"
  .venv/bin/python -m pip install -e ".[plot,fast]"
fi

if [ "$GUI" = 1 ]; then
  .venv/bin/python -m gnsslab.desktop $DESKTOP_ARG
  if [ "$(uname)" = "Linux" ]; then
    echo
    echo "Note for Linux: if the interface does not start (error about 'xcb'), system libraries"
    echo "are missing, e.g. Debian/Ubuntu: sudo apt install libxcb-cursor0 libxkbcommon-x11-0"
  fi
fi

chmod +x start.sh 2>/dev/null || true
echo
echo "Done. Start the user interface:  ./start.sh   (or the 'GNSS-Lab' icon on the desktop)"
echo "Command line:                    .venv/bin/gnsslab --help"
