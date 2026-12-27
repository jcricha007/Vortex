@echo off
setlocal
if "%~1"=="" (
    echo Drop a run directory, .foam or VTK file onto View-Vortex.cmd.
    pause
    exit /b 1
)
set "dataset=%~f1"
cd /d "%~dp0"
if defined VORTEX_VIEWER_PYTHON (
    "%VORTEX_VIEWER_PYTHON%" -m vortex.view "%dataset%"
) else if exist ".venv\Scripts\python.exe" (
    ".venv\Scripts\python.exe" -m vortex.view "%dataset%"
) else if exist "%LocalAppData%\Programs\Python\Python312\python.exe" (
    "%LocalAppData%\Programs\Python\Python312\python.exe" -m vortex.view "%dataset%"
) else (
    python -m vortex.view "%dataset%"
)
if errorlevel 1 pause
