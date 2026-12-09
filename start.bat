@echo off
rem Startet die GPS-Lab-Oberflaeche (Windows). Optional: Pfad einer Aufnahme.
cd /d "%~dp0"
if not exist ".venv\Scripts\pythonw.exe" (
  echo GPS-Lab ist noch nicht installiert - bitte zuerst installieren.bat ausfuehren.
  pause
  exit /b 1
)
start "" ".venv\Scripts\pythonw.exe" -m gpslab.gui %*
