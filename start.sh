#!/usr/bin/env bash
# Startet die GPS-Lab-Oberfläche (macOS/Linux). Optional: Pfad einer Aufnahme.
cd "$(dirname "$0")"
if [ ! -x .venv/bin/python ]; then
  echo "GPS-Lab ist noch nicht installiert – bitte zuerst ./installieren.sh ausführen."
  exit 1
fi
exec .venv/bin/python -m gpslab.gui "$@"
