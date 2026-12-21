"""2. bölüm: çözümlü sorular. Soru seçilir, çözüm adım adım tahtada gösterilir (◀ ▶)."""

import streamlit as st

from cekirdek.sunum import adim_adim, sayfa_basligi, yaz
from sorular import SORULAR


def goster():
    sayfa_basligi("Çözümlü sorular",
                  "Her adım ayrı bir tahtada. Sonraki ile ilerle ya da tüm adımları aç.")
    secim = st.selectbox("Soru", range(len(SORULAR)), format_func=lambda i: SORULAR[i]["baslik"])
    s = SORULAR[secim]
    with st.container(border=True, key="soru_kart"):
        st.markdown(f'<div class="soru-baslik">{s["baslik"]}</div>'
                    f'<div class="soru-kaynak">{s["kaynak"]}</div>', unsafe_allow_html=True)
        yaz(s["metin"].strip().replace("\n", "\n\n"))
        st.info("**Bu soruyu farklı yapan:** " + s["neden"])
    adim_adim(f"soru{secim}", s["fonk"])
