@echo off
cd /d "%~dp0"
if not exist "..\python\python.exe" (
    echo Bundled Python not found. Run test_resource_manager.py with the app Python.
    pause
    exit /b 1
)
"..\python\python.exe" test_resource_manager.py
if errorlevel 1 (
    echo Scheduler test FAILED. Send the output to the developer.
) else (
    echo Scheduler test PASS.
)
pause
