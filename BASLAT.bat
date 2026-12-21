@echo off
chcp 65001 >nul
cd /d "%~dp0"
echo Gerekli paketler kontrol ediliyor (ilk seferde biraz surer)...
python -m pip install --quiet -r requirements.txt
python -m streamlit run app.py
pause
