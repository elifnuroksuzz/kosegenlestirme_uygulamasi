# -*- coding: utf-8 -*-
"""
KÖŞEGENLEŞTİRME VE UYGULAMALARI · Mühendislik Matematiği 2
Cemal Koç, Basic Linear Algebra, Bölüm 6

ANA DOSYA. Çalıştırma (bu klasörün içindeyken):
    pip install -r requirements.txt
    streamlit run app.py
VS Code'da ▶ (Run) ya da F5 ile de açılır; tarayıcıda http://localhost:8501 adresinde web ekranı gelir.

HAZIR MATEMATİK KÜTÜPHANESİ YOK: hesapların hepsi cekirdek/ klasöründe elle yazıldı
(sadece Python'un kendi fractions ve math modülleri). Streamlit sadece ekranı çizer.

Klasör yapısı (anlatım sırası, temelden üste):
    cekirdek/sayilar.py          → kesirler, karekök ayırma, c·√m sayıları
    cekirdek/polinom.py          → polinom sınıfı, rasyonel kök teoremi (özdeğerler)
    cekirdek/matris.py           → matris sınıfı, determinant (elementer satır işlemleriyle üst üçgen)
    cekirdek/satir_indirgeme.py  → Gauss-Jordan, özvektörler, rank, ters matris
    cekirdek/ustel.py            → e^(λt) ve λᵏ toplamları
    cekirdek/kosegenlestirme.py  → ANA ALGORİTMA ve tüm sağlamalar
    cekirdek/uygulamalar.py      → X' = AX, Aᵏ, Cayley-Hamilton, kuadrik
    cekirdek/latex.py, sunum.py  → ekrana yazma ve tasarım
    sorular/                     → her çözümlü soru ayrı dosya (coz() + BILGI)
    sayfalar/                    → konu.py, cozumlu_sorular.py, algoritma.py (kod anlatımı + deneme)
"""

import streamlit as st

# ▶ ile "python app.py" olarak açılırsa kendini Streamlit ile yeniden başlatır.
if __name__ == "__main__":
    from streamlit import runtime

    if not runtime.exists():
        import subprocess
        import sys

        subprocess.run([sys.executable, "-m", "streamlit", "run", __file__])
        sys.exit()

st.set_page_config(page_title="Köşegenleştirme", layout="wide")

from cekirdek.sunum import stil_yukle  # noqa: E402  (set_page_config önce gelmeli)
from sayfalar import algoritma, cozumlu_sorular, konu  # noqa: E402

stil_yukle()

SAYFALAR = {
    "Konu anlatımı": konu.goster,
    "Çözümlü sorular": cozumlu_sorular.goster,
    "Algoritma ve kod": algoritma.goster,
}
st.sidebar.markdown('<div class="yan-baslik">Köşegenleştirme</div>', unsafe_allow_html=True)
secilen = st.sidebar.radio("Bölüm", list(SAYFALAR), label_visibility="collapsed")
st.sidebar.divider()
st.sidebar.markdown(
    "**Tahtadaki renkler**"
    '<div class="marker"><i style="background:#1E40AF"></i>matematik</div>'
    '<div class="marker"><i style="background:#FDE68A;border:1px solid #E5C96A"></i>özdeğerler</div>'
    '<div class="marker"><i style="background:#7C3AED"></i>özvektörler</div>'
    '<div class="marker"><i style="background:#DC2626"></i>satır / sütun işlemleri</div>'
    '<div class="marker"><i style="background:#15803D"></i>sonuçlar ve sağlamalar</div>',
    unsafe_allow_html=True)
st.sidebar.caption("Mühendislik Matematiği 2 — Cemal Koç, Bölüm 6")
SAYFALAR[secilen]()
