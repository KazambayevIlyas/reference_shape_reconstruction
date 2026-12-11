@echo off
cd /d "%~dp0"
python -m pip install -r python/requirements.txt
if errorlevel 1 goto end
python run_all.py
:end
pause
