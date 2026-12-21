"""Sunum katmanı: renkli tema, animasyonlar ve ADIM ADIM gezinme.

Çözücü fonksiyonlar ekrana doğrudan st.xxx ile değil, buradaki sarmalayıcılarla yazar
(baslik, yaz, formul, sagla, bilgi, uyari, hata, basari). Böylece:
  * "Adım adım" modunda yalnızca seçili adımın içeriği gösterilir (◀ ▶ ile gezilir),
  * "Tümünü göster" modunda her adım ayrı renkli bir kartta alt alta çıkar,
  * adım modu kapalıyken (ör. İspat sekmelerinde) her şey normal şekilde yazılır.
"""

import re

import streamlit as st
import streamlit.components.v1 as components

# ---------------------------------------------------------------------------
# Tasarım: derste kullanılan iki yüzey
#   * Çözümler -> beyaz tahta (alüminyum çerçeve, marker mürekkebi)
#   * Konu anlatımı -> kareli defter sayfası (kırmızı kenar çizgisi)
# Renkler tahta marker'larıdır; projeksiyonda okunsun diye açık zemin.
# ---------------------------------------------------------------------------
RENK = {
    "murekkep": "#1E40AF",  # mavi marker: tüm matematik
    "islem": "#DC2626",     # kırmızı marker: satır/sütun işlemleri
    "sonuc": "#15803D",     # yeşil marker: sonuç matrisleri, sağlamalar
    "vektor": "#7C3AED",    # mor marker: özvektörler
    "fosfor": "#FDE68A",    # fosforlu kalem: özdeğerler
}


def renkli(latex, tur):
    """LaTeX ifadesini marker rengine boyar; özdeğerler fosforlu kalemle işaretlenir."""
    if tur == "ozdeger":
        return r"\colorbox{" + RENK["fosfor"] + "}{$" + latex + "$}"
    return r"{\color{" + RENK[tur] + "}{" + latex + "}}"


_CSS = """
<style>
/* Yazı tipleri uygulamanın içinde (static/), internet olmadan da çalışır */
@font-face { font-family: 'Caveat'; src: url('app/static/Caveat.ttf') format('truetype'); font-weight: 400 700; font-display: swap; }
@font-face { font-family: 'Atkinson Hyperlegible Next'; src: url('app/static/AtkinsonHyperlegibleNext.ttf') format('truetype'); font-weight: 200 800; font-display: swap; }

:root {
  --duvar: #EEF1F4;      /* sınıf duvarı */
  --tahta: #FCFDFE;      /* tahta yüzeyi */
  --cerceve: #AEB7C2;    /* alüminyum çerçeve */
  --cerceve-koyu: #7E8894;
  --yazi: #1F2933;
  --mavi: #1E40AF;
  --kirmizi: #DC2626;
  --yesil: #15803D;
  --kare: #DCE6F2;       /* defter kareleri */
  --el: 'Caveat', 'Segoe Print', cursive;
  --govde: 'Atkinson Hyperlegible Next', 'Atkinson Hyperlegible', 'Segoe UI', system-ui, sans-serif;
}

/* Gövde yazısı: okunaklı, projeksiyonda net */
html, body, .stApp, .stMarkdown, p, li, label, input, textarea, button, [data-testid="stWidgetLabel"] {
  font-family: var(--govde);
}
.stApp { background: var(--duvar); color: var(--yazi); }
[data-testid="stMainBlockContainer"] { max-width: 100%; padding: 2.5rem 3rem 3rem; }
.stMarkdown p, .stMarkdown li { font-size: 1.06rem; line-height: 1.6; }

/* Matematik mavi marker mürekkebiyle */
.katex { color: var(--mavi); }
.katex-display { font-size: 1.14em; margin: .55em 0; }

/* --- Kenar çubuğu --- */
section[data-testid="stSidebar"] { background: #E3E8EE; border-right: 1px solid #CDD5DE; }
.yan-baslik { font-family: var(--el); font-size: 2.1rem; font-weight: 700; color: var(--mavi); line-height: 1; margin: .2rem 0 .6rem; }
.marker { display:flex; align-items:center; gap:.55rem; margin:.28rem 0; font-size:.98rem; }
.marker i { width: 30px; height: 9px; border-radius: 5px; display:inline-block; }

/* --- Sayfa başlığı (el yazısı) --- */
.sayfa-baslik { font-family: var(--el); font-weight: 700; font-size: 3.4rem; line-height: 1; color: var(--yazi); margin: 0 0 .25rem; }
.sayfa-alt { font-size: 1.05rem; color: #52606D; margin: 0 0 1.4rem; max-width: 62ch; }

/* --- Beyaz tahta: her adım bir tahta --- */
div[class*="st-key-kart_"] {
  background: var(--tahta);
  border: 9px solid var(--cerceve) !important;
  border-radius: 7px !important;
  box-shadow: inset 0 0 0 1px var(--cerceve-koyu), 0 1px 0 1px var(--cerceve-koyu), 0 12px 22px -14px rgba(31,41,51,.45);
  padding: 14px 22px 18px !important;
  position: relative;
  margin-bottom: 26px;
}
/* tahtanın altındaki marker rafı */
div[class*="st-key-kart_"]::after {
  content: ""; position: absolute; left: 6%; right: 6%; bottom: -21px; height: 9px;
  background: linear-gradient(#B9C2CC, #8F99A5); border-radius: 0 0 5px 5px;
}
.adim-baslik { display:flex; align-items:center; gap:14px; margin: 0 0 .4rem; }
.adim-no {
  flex: none; width: 46px; height: 46px; display:grid; place-items:center;
  font-family: var(--el); font-weight: 700; font-size: 1.7rem; color: var(--kirmizi);
  border: 2.5px solid var(--kirmizi); border-radius: 52% 46% 55% 44% / 47% 55% 45% 53%;
  transform: rotate(-4deg);
}
.adim-ad { font-family: var(--el); font-weight: 700; font-size: 2.15rem; line-height: 1.05; color: var(--mavi); }

/* Tek animasyon: adım açılınca satırlar tahtaya yazılıyormuş gibi sırayla belirir */
@keyframes yazilir { from { opacity: 0; clip-path: inset(-20px 100% -20px -20px); } to { opacity: 1; clip-path: inset(-20px -20px -20px -20px); } }
div[class*="st-key-kart_"] [data-testid="stElementContainer"] { animation: yazilir .5s ease-out both; }
""" + "\n".join(
    f'div[class*="st-key-kart_"] [data-testid="stElementContainer"]:nth-child({i}) {{ animation-delay: {0.16 * (i - 1):.2f}s; }}'
    for i in range(2, 40)
) + """
@media (prefers-reduced-motion: reduce) {
  div[class*="st-key-kart_"] [data-testid="stElementContainer"] { animation: none; }
}

/* --- Sağlama ve not kutuları: marker notu gibi, sol çizgili --- */
div[data-testid="stAlertContainer"] { background: transparent !important; border-radius: 0 !important;
  border-left: 5px solid #94A3B8; padding-left: .2rem; }
div[data-testid="stAlertContainer"]:has([data-testid="stAlertContentSuccess"]) { border-left-color: var(--yesil); background: #F0FAF3 !important; }
div[data-testid="stAlertContainer"]:has([data-testid="stAlertContentError"])   { border-left-color: var(--kirmizi); background: #FEF2F2 !important; }
div[data-testid="stAlertContainer"]:has([data-testid="stAlertContentWarning"]) { border-left-color: #D97706; background: #FFFBEB !important; }
div[data-testid="stAlertContainer"]:has([data-testid="stAlertContentInfo"])    { border-left-color: var(--mavi); background: #EFF4FF !important; }
div[data-testid="stAlertContainer"] [data-testid="stMarkdownContainer"] p { color: var(--yazi) !important; }

/* --- Gezinme: tahtanın üstündeki kontrol şeridi --- */
div[class*="st-key-gezinme_"] {
  scroll-margin-top: 70px;
  background: #FFFFFF; border: 1px solid #CDD5DE !important; border-radius: 10px !important;
  padding: 10px 14px !important;
}
[data-testid="stProgressBarTrack"] { background: #E3E8EE !important; height: 7px !important; border-radius: 4px; }
[data-testid="stProgressBarTrack"] > div { background: var(--mavi) !important; border-radius: 4px; transition: transform .35s ease; }
button[data-testid="stBaseButton-primary"] { background: var(--mavi) !important; border-color: var(--mavi) !important; color: #fff !important; }
button[data-testid="stBaseButton-primary"]:hover { background: #1E3A8A !important; }
.stButton > button { border-radius: 8px; font-weight: 600; }
button:focus-visible { outline: 3px solid #93C5FD !important; outline-offset: 2px; }

/* --- Kareli defter sayfası (konu anlatımı, soru metni) --- */
div[class*="st-key-defter"], div[class*="st-key-soru_kart"] {
  background-color: #FFFFFF;
  background-image:
    linear-gradient(90deg, transparent 54px, #F2A8A8 54px, #F2A8A8 56px, transparent 56px),
    linear-gradient(var(--kare) 1px, transparent 1px),
    linear-gradient(90deg, var(--kare) 1px, transparent 1px);
  background-size: 100% 100%, 26px 26px, 26px 26px;
  border: 1px solid #D5DCE4 !important; border-radius: 3px !important;
  box-shadow: 0 1px 2px rgba(31,41,51,.08), 0 10px 24px -18px rgba(31,41,51,.4);
  padding: 22px 30px 26px 76px !important;
}
.defter-baslik { font-family: var(--el); font-weight: 700; font-size: 2.3rem; color: var(--mavi); margin: 1.1rem 0 .1rem; line-height: 1.1; }
.defter-baslik:first-child { margin-top: 0; }
.soru-baslik { font-family: var(--el); font-weight: 700; font-size: 1.95rem; color: var(--yazi); line-height: 1.1; margin: 0 0 .2rem; }
.soru-kaynak { color: #52606D; font-size: .95rem; margin-bottom: .4rem; }

/* Tablolar defterde okunaklı */
.stMarkdown table { background: #fff; }

/* Konu başlığındaki büyük formül: başlıkla aynı hizada */
div[class*="st-key-kapak_formul"] .katex-display,
div[class*="st-key-kapak_formul"] .katex-display > .katex { text-align: left !important; margin: .2rem 0 1.2rem; }
div[class*="st-key-kapak_formul"] [data-testid="stMarkdown"] > div { margin-left: 0 !important; margin-right: auto !important; }
.kapak { display:flex; flex-wrap: wrap; align-items: baseline; gap: .4rem 2.2rem; margin-bottom: .4rem; }
</style>
"""


def stil_yukle():
    st.markdown(_CSS, unsafe_allow_html=True)


def sayfa_basligi(baslik, alt=""):
    """El yazısıyla sayfa başlığı ve kısa açıklama."""
    st.markdown(f'<div class="sayfa-baslik">{baslik}</div>'
                + (f'<p class="sayfa-alt">{alt}</p>' if alt else ""), unsafe_allow_html=True)


def _kaydir(anahtar, secili):
    """Adım değişince sayfayı gezinme şeridine kaydırır (yeni adım ekranda görünsün)."""
    components.html(
        f"""<script>
        // adım {secili}
        setTimeout(() => {{
          const el = window.parent.document.querySelector('.st-key-gezinme_ust_{anahtar}');
          if (el) el.scrollIntoView({{behavior: 'smooth', block: 'start'}});
        }}, 250);
        </script>""", height=0)


# ---------------------------------------------------------------------------
# Adım denetleyicisi
# ---------------------------------------------------------------------------
class _Durum:
    def __init__(self):
        self.sifirla()

    def sifirla(self, aktif=False, hepsi=True, secili=0, kok=None, anahtar=""):
        self.aktif, self.hepsi, self.secili, self.kok, self.anahtar = aktif, hepsi, secili, kok, anahtar
        self.sayac = -1
        self.basliklar = []
        self.hedef = None
        self.onek = ""


_d = _Durum()


def _gorunur():
    if not _d.aktif or _d.sayac < 0:
        return True
    return _d.hepsi or _d.sayac == _d.secili


def _yer():
    """Yazılacak yer: aktif adımın kartı, yoksa normal sayfa."""
    if _d.aktif:
        return _d.hedef if (_d.sayac >= 0 and _d.hedef is not None) else _d.kok
    return st


def _temiz_baslik(metin):
    return re.sub(r"^Adım\s*\d+\s*:\s*", "", metin)


def onek(metin=""):
    """Sonraki adım adlarının başına eklenecek kısa etiket (ör. "k = 4 · ")."""
    _d.onek = metin


def baslik(metin):
    """Yeni bir adım başlatır."""
    ad = _d.onek + _temiz_baslik(metin)
    if not _d.aktif:
        st.markdown(f'<div class="defter-baslik" style="font-size:1.7rem">{ad}</div>', unsafe_allow_html=True)
        return
    _d.sayac += 1
    _d.basliklar.append(ad)
    if _gorunur():
        _d.hedef = _d.kok.container(border=True, key=f"kart_{_d.anahtar}_{_d.sayac}")
        _d.hedef.markdown(
            f'<div class="adim-baslik"><span class="adim-no" aria-label="Adım {_d.sayac + 1}">{_d.sayac + 1}</span>'
            f'<span class="adim-ad">{ad}</span></div>', unsafe_allow_html=True)
    else:
        _d.hedef = None


def _duzenle(metin):
    """Tek satırlık $$...$$ formüllerini ayrı paragraf yapar (yoksa satır içine sıkışır)."""
    return re.sub(r"(?m)^[ \t]*(\$\$.+?\$\$)[ \t]*$", r"\n\1\n", metin)


def yaz(metin):
    if _gorunur():
        _yer().markdown(_duzenle(metin))


def formul(s):
    if _gorunur():
        if "matrix" in s:  # kesirli matrislerde satırlar üst üste binmesin
            s = r"\def\arraystretch{1.45}" + s
        _yer().latex(s)


def sagla(dogru, metin):
    """Sağlama sonucu: yeşil (doğru) ya da kırmızı (yanlış) kutu."""
    if not _gorunur():
        return
    if dogru:
        _yer().success("✅ **Sağlama:** " + metin)
    else:
        _yer().error("❌ **Sağlama başarısız:** " + metin)


def bilgi(metin):
    if _gorunur():
        _yer().info(metin)


def uyari(metin):
    if _gorunur():
        _yer().warning(metin)


def hata(metin):
    if _gorunur():
        _yer().error(metin)


def basari(metin):
    if _gorunur():
        _yer().success(metin)


def _git(anahtar, deger):
    st.session_state[f"adim_{anahtar}"] = deger


def adim_adim(anahtar, fonk):
    """fonk() içindeki her baslik() bir adım olur; ◀ ▶ ile tek tek gezilir."""
    adim_k, hepsi_k = f"adim_{anahtar}", f"hepsi_{anahtar}"
    st.session_state.setdefault(adim_k, 0)
    hepsi = st.session_state.get(hepsi_k, False)
    ust = st.container(border=True, key=f"gezinme_ust_{anahtar}")
    kok = st.container()
    alt = st.container()
    _d.sifirla(aktif=True, hepsi=hepsi, secili=st.session_state[adim_k], kok=kok, anahtar=anahtar)
    try:
        fonk()
    finally:
        basliklar = list(_d.basliklar)
        _d.sifirla()
    n = len(basliklar)
    if n == 0:
        return
    secili = min(st.session_state[adim_k], n - 1)
    if secili != st.session_state[adim_k]:
        st.session_state[adim_k] = secili
        st.rerun()

    with ust:
        c1, c2 = st.columns([3, 1])
        with c2:
            st.toggle("Tüm adımları göster", key=hepsi_k)
        if not hepsi:
            with c1:
                st.progress((secili + 1) / n, text=f"Adım {secili + 1} / {n}")
            b1, b2, b3 = st.columns([1, 3, 1])
            b1.button("◀ Önceki", key=f"geri_u_{anahtar}", disabled=secili == 0,
                      on_click=_git, args=(anahtar, secili - 1), use_container_width=True)
            sec = b2.selectbox("Adıma git", range(n), index=secili, label_visibility="collapsed",
                               format_func=lambda i: f"Adım {i + 1}: {basliklar[i]}")
            if sec != secili:
                st.session_state[adim_k] = sec
                st.rerun()
            b3.button("Sonraki ▶", key=f"ileri_u_{anahtar}", disabled=secili == n - 1, type="primary",
                      on_click=_git, args=(anahtar, secili + 1), use_container_width=True)
        else:
            with c1:
                st.markdown(f"{n} adımın hepsi aşağıda.")
    if not hepsi:
        with alt:
            if secili > 0:
                _kaydir(anahtar, secili)
            a1, a2, a3 = st.columns([1, 3, 1])
            a1.button("◀ Önceki", key=f"geri_a_{anahtar}", disabled=secili == 0,
                      on_click=_git, args=(anahtar, secili - 1), use_container_width=True)
            a2.markdown(f"<div style='text-align:center;opacity:.75;padding-top:8px'>Adım {secili + 1} / {n}</div>",
                        unsafe_allow_html=True)
            if secili < n - 1:
                a3.button("Sonraki ▶", key=f"ileri_a_{anahtar}", type="primary",
                          on_click=_git, args=(anahtar, secili + 1), use_container_width=True)
            else:
                a3.button("↺ Baştan", key=f"bas_a_{anahtar}", on_click=_git, args=(anahtar, 0),
                          use_container_width=True)
