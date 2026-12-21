# -*- coding: utf-8 -*-
"""
KÖŞEGENLEŞTİRME VE UYGULAMALARI · Mühendislik Matematiği 2
Cemal Koç, Basic Linear Algebra, Bölüm 6

ANA DOSYA. Çalıştırma (bu klasörün içindeyken):
    pip install -r requirements.txt
    streamlit run app.py
VS Code'da ▶ (Run) ya da F5 ile de açılır; tarayıcıda http://localhost:8501 adresinde web ekranı gelir.

Klasör yapısı:
    app.py                     → ana menü (bu dosya)
    cekirdek/                  → matematik motoru
        yardimci.py            → semboller, LaTeX yazdırma, sağlama kutuları, iç çarpım, norm
        giris.py               → kullanıcının yazdığı matris/vektörü okuma
        satir_indirgeme.py     → Gauss-Jordan, satır işlemlerini kaydeder
        kosegenlestirme.py     → özdeğer, özvektör, Gram-Schmidt, Q / P, tüm sağlamalar
        uygulamalar.py         → X' = AX, Aᵏ, Cayley-Hamilton, kuadrik
    sorular/                   → her çözümlü soru ayrı dosya (coz() + BILGI)
    sayfalar/                  → konu.py, cozumlu_sorular.py, ispat.py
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
from sayfalar import cozumlu_sorular, ispat, konu  # noqa: E402

stil_yukle()

SAYFALAR = {
    "Konu anlatımı": konu.goster,
    "Çözümlü sorular": cozumlu_sorular.goster,
    "Kendin dene": ispat.goster,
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
