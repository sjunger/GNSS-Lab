@echo off
rem Install GNSS-Lab (Windows)
rem Requirement: Python 3.9 or newer from python.org (with the "py" launcher).
rem Creates .venv, installs GNSS-Lab with the user interface and creates shortcuts
rem on the desktop and in the start menu.
setlocal
cd /d "%~dp0"

set PY=
where py >nul 2>nul && set PY=py -3
if not defined PY (
  where python >nul 2>nul && set PY=python
)
if not defined PY (
  echo Python 3 was not found. Please install it from https://www.python.org
  echo ^(tick "Add python.exe to PATH"^) and run this script again.
  pause
  exit /b 1
)
%PY% -c "import sys; sys.exit(0 if sys.version_info >= (3, 9) else 1)"
if errorlevel 1 (
  echo Python is too old - version 3.9 or newer is required.
  pause
  exit /b 1
)

if not exist ".venv\Scripts\python.exe" (
  echo Creating virtual environment .venv ...
  %PY% -m venv .venv || (pause & exit /b 1)
)
".venv\Scripts\python.exe" -m pip install --upgrade pip >nul
echo Installing GNSS-Lab with user interface ...
".venv\Scripts\python.exe" -m pip install -e ".[gui]" || (pause & exit /b 1)
".venv\Scripts\python.exe" -m gnsslab.desktop %*

echo.
echo Done. Start: "GNSS-Lab" icon on the desktop or start.bat
echo Command line: .venv\Scripts\gnsslab --help
pause
