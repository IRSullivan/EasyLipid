@echo off
cd /d "%~dp0"
if exist ".venv\Scripts\python.exe" (
    ".venv\Scripts\python.exe" mzml_local.py serve
) else (
    python mzml_local.py serve
)
if errorlevel 1 pause
