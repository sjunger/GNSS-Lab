@echo off
rem GPS-Lab installieren (Windows)
rem Voraussetzung: Python 3.9 oder neuer von python.org (mit "py"-Launcher).
rem Legt .venv an, installiert GPS-Lab mit Oberflaeche und erstellt Verknuepfungen
rem auf dem Desktop und im Startmenue.
setlocal
cd /d "%~dp0"

set PY=
where py >nul 2>nul && set PY=py -3
if not defined PY (
  where python >nul 2>nul && set PY=python
)
if not defined PY (
  echo Python 3 wurde nicht gefunden. Bitte von https://www.python.org installieren
  echo ^(Haken bei "Add python.exe to PATH" setzen^) und dieses Skript erneut starten.
  pause
  exit /b 1
)
%PY% -c "import sys; sys.exit(0 if sys.version_info >= (3, 9) else 1)"
if errorlevel 1 (
  echo Python ist zu alt - benoetigt wird Version 3.9 oder neuer.
  pause
  exit /b 1
)

if not exist ".venv\Scripts\python.exe" (
  echo Lege virtuelle Umgebung .venv an ...
  %PY% -m venv .venv || (pause & exit /b 1)
)
".venv\Scripts\python.exe" -m pip install --upgrade pip >nul
echo Installiere GPS-Lab mit Oberflaeche ...
".venv\Scripts\python.exe" -m pip install -e ".[gui]" || (pause & exit /b 1)
".venv\Scripts\python.exe" -m gpslab.desktop %*

echo.
echo Fertig. Start: Symbol "GPS-Lab" auf dem Desktop oder start.bat
echo Kommandozeile: .venv\Scripts\gpslab --help
pause
