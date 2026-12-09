@echo off
rem Starts the GPS-Lab user interface (Windows). Optional: path of a recording.
cd /d "%~dp0"
if not exist ".venv\Scripts\pythonw.exe" (
  echo GPS-Lab is not installed yet - please run install.bat first.
  pause
  exit /b 1
)
start "" ".venv\Scripts\pythonw.exe" -m gpslab.gui %*
