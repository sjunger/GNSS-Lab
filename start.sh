#!/usr/bin/env bash
# Starts the GNSS-Lab user interface (macOS/Linux). Optional: path of a recording.
cd "$(dirname "$0")"
if [ ! -x .venv/bin/python ]; then
  echo "GNSS-Lab is not installed yet – please run ./install.sh first."
  exit 1
fi
exec .venv/bin/python -m gnsslab.gui "$@"
