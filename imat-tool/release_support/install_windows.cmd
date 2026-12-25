@echo off
setlocal
cd /d "%~dp0\.."
echo iMAT-Extended source environment setup. Requires installed Python 3.10.
echo This creates or uses .venv and installs pinned packages; no solver licenses are bundled.
choice /C YN /N /M "Continue with environment setup? [Y/N] "
if errorlevel 2 exit /b 1
where py >nul 2>&1
if errorlevel 1 (
  echo Install Python 3.10 from python.org first.
  pause
  exit /b 1
)
py -3.10 imat_gui.py
if errorlevel 1 pause
