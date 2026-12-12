@echo off
cd /d "%~dp0"
python mzml_local.py serve
if errorlevel 1 pause
