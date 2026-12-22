@echo off
chcp 65001 >nul
cd /d "%~dp0"
echo Gerekli paketler kontrol ediliyor (ilk seferde biraz surer)...
if exist kutuphaneler (
  rem Internet gerekmez: paketler kutuphaneler klasorunden kurulur
  python -m pip install --quiet --no-index --find-links kutuphaneler -r requirements.txt || python -m pip install --quiet -r requirements.txt
) else (
  python -m pip install --quiet -r requirements.txt
)
python -m streamlit run app.py
pause
