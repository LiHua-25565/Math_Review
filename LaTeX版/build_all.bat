@echo off
cd /d "%~dp0"
set "PY=C:/Users/light/.workbuddy/binaries/python/versions/3.13.12/python.exe"
if not exist "%PY%" set "PY=python"
"%PY%" build_latex.py
pause
