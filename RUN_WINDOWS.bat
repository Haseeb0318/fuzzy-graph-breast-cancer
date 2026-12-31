@echo off
cd /d "%~dp0"
py -c "import numpy, pandas, scipy, statsmodels, matplotlib, openpyxl" 2>nul
if errorlevel 1 py -m pip install numpy pandas scipy statsmodels matplotlib openpyxl
if errorlevel 1 goto end
echo Choose your Excel sheet in the window that opens.
py code\run_pipeline.py
:end
pause
