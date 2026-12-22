"""ALGORİTMA VE KOD sayfası: kodu hiç açmadan anlatmak için.

Her sekme algoritmanın bir parçasıdır ve aynı düzende ilerler:
    Fikir → Formül → Kod (gerçek dosyadan otomatik alınır) → Satır satır → Dene
Kod parçaları inspect.getsource ile doğrudan çekirdek dosyalarından okunur; kod değişirse
bu sayfa da kendiliğinden güncellenir.
"""

import hashlib
import inspect
import re
import textwrap
from fractions import Fraction
from pathlib import Path

import streamlit as st

from cekirdek.giris import matris_oku, satir_bol
from cekirdek.kosegenlestirme import (
    ayrisim_goster, birim_yap, carpan_ayirarak_indir, carpanlari, dik_mi, gs_adimi, karakteristik_matris, karakteristik_polinom,
    kosegenlestir, kosegenlestir_sade, ozdeger_adaylari, ozet_goster, ozdeger_sagla, ozvektor_goster, ozvektorler, simetrik_mi, ters_goster,
)
from cekirdek.latex import L, carpanli_yazi
from cekirdek.matris import Matris, ic_carpim_degeri
from cekirdek.polinom import Polinom
from cekirdek.satir_indirgeme import satir_indirge, ters
from cekirdek.sunum import adim_adim, formul, sagla, sayfa_basligi
from cekirdek.uygulamalar import cayley_hamilton_goster, k_icin, kuvvet_goster, kuvvet_matrisi_yazi, ode_goster
from cekirdek.ustel import UstelToplam
from sayfalar.ispat import ozvektor_mu_dene, teorem_dene, vektor_dene

KOK = Path(__file__).resolve().parent.parent
SORU1 = "4 -12 -3\n1 -3 -1\n1 -4 0"


# =============================================================================
# 6. KENDİN DENE: bütün adımlar tek yerde
# =============================================================================

ORNEKLER = {2: "2 1\n1 2", 3: SORU1, 4: "2 1 0 0\n0 2 0 0\n0 0 1 1\n0 0 0 3",
            5: "1 0 0 0 0\n0 2 1 0 0\n0 0 3 0 0\n0 0 0 3 1\n0 0 0 0 4"}


def kendin_dene():
    st.markdown("#### 🧪 Kendin dene: bütün adımlar")
    st.markdown("Matrisi yaz; program **bütün adımları** sırayla çözer: λI − A, determinant (satır/sütun işlemleri), "
                "özdeğerler ve sağlama, özvektörler, köşegenleşir mi, simetrik mi, P, D, P⁻¹ ve P⁻¹AP = D. "
                "Adımlar arasında ◀ ▶ ile gez ya da **Tüm adımları göster**'i aç.")
    c1, c2 = st.columns([1, 2.2])
    with c1:
        boyut = st.selectbox("Matris kaç × kaç?", [2, 3, 4, 5], index=1, format_func=lambda k: f"{k} × {k}",
                             key="alg_k_n")
        metin = st.text_area(f"Matris A ({boyut} × {boyut})", ORNEKLER[boyut], height=40 + 26 * boyut,
                             key=f"alg_k_A{boyut}",
                             help=f"{boyut} satır, her satırda {boyut} sayı (boşlukla). Kesir de olur: 1/2")
        st.caption("✏️ Sayıları değiştir, sonra **Ctrl + Enter**'a bas.")
        ode = st.checkbox("X' = AX sistemini de çöz", key="alg_k_ode")
        x0 = st.text_input("X(0) (isteğe bağlı, ör. 1 1 1)", "", key="alg_k_x0") if ode else ""
        kuv = st.checkbox("Aᵏ formülünü de bul", key="alg_k_kuv")
        ch = st.checkbox("Cayley-Hamilton ile A⁻¹ de bul", key="alg_k_ch")
    with c2:
        try:
            A = matris_oku(metin)
            if not A.kare_mi() or A.satir_sayisi != boyut:
                raise ValueError(f"{boyut} × {boyut} matris girilmeli ({boyut} satır, her satırda {boyut} sayı)")
            X0 = Matris.vektor(satir_bol(x0)) if (ode and x0.strip()) else None
            if X0 is not None and X0.satir_sayisi != A.satir_sayisi:
                raise ValueError("X(0) boyutu matrisle uyuşmuyor")
        except Exception as e:  # kullanıcı girişi hatalarını göster
            st.error(f"Giriş okunamadı: {e}")
            return
        formul("A = " + L(A))

        def coz():
            r = kosegenlestir(A)                       # Adım 1–5: tamamı adım adım
            if r and r.get("kosegen"):
                if ode:
                    ode_goster(A, r, X0)
                if kuv:
                    kuvvet_goster(A, r)
                ozet_goster(r)                         # P, D, Aᵏ, e^(At), A⁻¹
            if ch:
                cayley_hamilton_goster(A)              # Δ(A) = 0'dan A⁻¹

        anahtar = "algk_" + hashlib.md5(f"{metin}|{ode}|{x0}|{kuv}|{ch}".encode()).hexdigest()[:10]
        adim_adim(anahtar, coz)


# =============================================================================
# SAYFA PARÇALARI (her sekmede aynı düzen)
# =============================================================================

def fikir(metin):
    st.markdown("#### 💡 Fikir\n" + textwrap.dedent(metin))


def formuller(*satirlar):
    st.markdown("#### ✏️ Formül")
    for s in satirlar:
        formul(s)


def kod(nesne, baslik=None):
    """Fonksiyonun/sınıf metodunun GERÇEK kaynak kodunu gösterir (kod, tıklayınca açılan kutuda)."""
    kaynak = textwrap.dedent(inspect.getsource(nesne))
    dosya = Path(inspect.getsourcefile(nesne)).resolve().relative_to(KOK).as_posix()
    ilk_satir = inspect.getsourcelines(nesne)[1]
    if baslik:
        st.markdown(f"**{baslik}**")
    yorum = inspect.getcomments(nesne) or ""
    for y in yorum.splitlines():                          # fonksiyonun üstündeki "# Ne işe yarar:" satırı
        if "Ne işe yarar:" in y:
            st.info("**Ne işe yarar:** " + y.split("Ne işe yarar:", 1)[1].strip())
    with st.expander(f"💻 Kodu göster: {nesne.__name__}", expanded=False):   # basmadan açılmaz
        st.caption(f"📄 `{dosya}`, {ilk_satir}. satır · gerçek koddan otomatik alındı")
        try:
            st.code(kaynak, language="python", line_numbers=True, wrap_lines=True)   # uzun satırlar alta kayar
        except TypeError:
            st.code(kaynak, language="python", line_numbers=True)                    # eski Streamlit sürümü


def satir_satir(*maddeler):
    st.markdown("#### 🔎 Kısaca\n" + "\n".join(f"{i}. {m}" for i, m in enumerate(maddeler, 1)))


def dene_basligi(metin=""):
    st.markdown("#### 🧪 Dene" + (f"\n{metin}" if metin else ""))


def matris_kutusu(etiket, varsayilan, anahtar, yukseklik=110):
    metin = st.text_area(etiket, varsayilan, height=yukseklik, key=anahtar,
                         help="Her satır bir satır; sayılar boşlukla ayrılır. Kesir de olur: 1/2")
    st.caption("✏️ Sayıları değiştir, sonra **Ctrl + Enter**'a bas (ya da kutunun dışına tıkla); çözüm yeniden hesaplanır.")
    return matris_oku(metin)


# =============================================================================
# 0. GENEL BAKIŞ
# =============================================================================

STANDART = {"fractions": "tam kesir aritmetiği (1/3 asla 0.333 olmaz)",
            "math": "ebob (gcd), yalnızca tam sayılar için",
            "re": "metin kalıbı arama (sadece ekran düzeni)",
            "inspect": "bu sayfada kodu göstermek için",
            "textwrap": "bu sayfada kod girintisini düzeltmek için",
            "pathlib": "dosya yolları",
            "hashlib": "ekrandaki adım durumunu hatırlamak için",
            "contextlib": "ekran düzeni",
            "subprocess": "app.py'yi ▶ ile açınca Streamlit'i başlatmak için",
            "sys": "app.py'yi ▶ ile açınca Streamlit'i başlatmak için"}
ARAYUZ = {"streamlit": "SADECE ekran (web arayüzü): yazı, kutu, düğme. Hesap yapmaz."}
BIZIM = {"cekirdek", "sayfalar", "sorular"}
YASAK = ["numpy", "sympy", "scipy", "pandas", "mpmath"]


def importlari_tara():
    """Projedeki bütün .py dosyalarının import satırlarını okur: {modül: {dosyalar}}"""
    bulunan = {}
    for yol in sorted(KOK.glob("**/*.py")):
        for satir in yol.read_text(encoding="utf-8").splitlines():
            m = re.match(r"(?:from|import)\s+([A-Za-z_][\w\.]*)", satir)
            if m:
                bulunan.setdefault(m.group(1).split(".")[0], set()).add(yol.relative_to(KOK).as_posix())
    return bulunan


def genel_bakis():
    formuller(r"P^{-1}AP = D \qquad (\text{P: özvektörler},\; D: \text{özdeğerler})")
    st.markdown("#### 🗺️ Algoritmanın akışı")
    akis = """
    digraph {
      rankdir=LR; bgcolor="transparent";
      node [shape=box, style="rounded,filled", fillcolor="#FFFDF5", color="#1E40AF", fontname="Helvetica", fontsize=11];
      edge [color="#64748B"];
      A [label="A matrisi"];
      K [label="1. λI − A\\nsatır işlemleri, (λ − r) dışarı"];
      O [label="2. Özdeğerler\\ndet(rI − A) = 0"];
      V [label="3. Özvektörler\\nGauss-Jordan"];
      C [label="4. Katlılık\\nkontrolü"];
      S [label="5. Simetrik mi?", shape=diamond];
      Q [label="Gram-Schmidt + birim\\nQᵀAQ = D"];
      P [label="P ve P⁻¹\\nP⁻¹AP = D"];
      N [label="Köşegenleşmez", fillcolor="#FEE2E2", color="#DC2626"];
      A -> K -> O -> V -> C -> S;
      C -> N [label=" özvektör az"];
      S -> Q [label=" evet"]; S -> P [label=" hayır"];
    }"""
    try:
        st.graphviz_chart(akis, width="stretch")          # yeni Streamlit sürümleri
    except TypeError:
        st.graphviz_chart(akis, use_container_width=True)  # eski sürümler

    st.markdown("#### 📦 Kullanılan kütüphaneler")
    bulunan = importlari_tara()
    tablo = "| Modül | Türü | Ne için |\n|---|---|---|\n"
    for ad in sorted(bulunan):
        if ad in BIZIM:
            continue
        if ad in STANDART:
            tablo += f"| `{ad}` | Python'un kendi içinde | {STANDART[ad]} |\n"
        elif ad in ARAYUZ:
            tablo += f"| `{ad}` | arayüz | {ARAYUZ[ad]} |\n"
        else:
            tablo += f"| `{ad}` | ⚠️ dış kütüphane | {', '.join(sorted(bulunan[ad]))} |\n"
    st.markdown(tablo)




# =============================================================================
# 1. KARAKTERİSTİK POLİNOM (satır işlemleri, (λ - r) çarpanını dışarı alarak)
# =============================================================================

def karakteristik():
    formuller(r"\lambda = r:\;\; C_1 + C_3 = 0 \;\Rightarrow\; C_1 \to C_1 + C_3 \;\Rightarrow\; C_1 = (\lambda - r)\cdot(\text{sabitler})",
              r"\text{1. sütun } (1, 0, 0) \;\Rightarrow\; \det = 1\cdot(\text{minör}),\qquad "
              r"\begin{vmatrix} a & b \\ c & d \end{vmatrix} = ad - bc")
    c1, c2 = st.columns([1.15, 1])
    with c1:
        st.markdown("#### 💻 Kod")
        kod(karakteristik_matris, "λI − A (işaretlerin değiştiği yer)")
        kod(carpan_ayirarak_indir, "Satır/sütun işlemleriyle (λ − r) çarpanını dışarı alma")
    with c2:
        dene_basligi("Matrisi yaz; satır/sütun işlemlerini ve çarpanları görelim.")
        try:
            A = matris_kutusu("Matris A", SORU1, "alg_c_A")
            if not A.kare_mi():
                raise ValueError("kare matris girilmeli")
            M = karakteristik_matris(A)
            n = A.satir_sayisi
            birim_l = Matris([[Polinom.lam() if i == j else Polinom([0]) for j in range(n)] for i in range(n)])
            st.markdown("Köşegende λ − aᵢᵢ, diğer bütün elemanların **işareti değişir** (−aᵢⱼ).")
            formul(r"\lambda I - A = " + L(birim_l) + " - " + L(A) + " = " + L(M))
            kokler, kalan = ayrisim_goster(M, ozdeger_adaylari(A))
            if kokler:
                formul(r"\Delta_A(\lambda) = 0 \;\Rightarrow\; " + carpanli_yazi(kokler, kalan) + r" = 0"
                       r"\;\Rightarrow\; \text{Ç} = \{" + r",\; ".join(L(r) for r in sorted(kokler)) + r"\}")
            p = karakteristik_polinom(A)
            sagla(p.deger(0) == (-1) ** n * A.det(),
                  f"$\\lambda = 0$ koyunca: $\\Delta(0) = {L(p.deger(0))} = (-1)^{{{n}}}\\det A$")
            sagla(p == M.det(), "Çarpanlara ayırmadan (düz üst üçgen) hesaplanan determinantla aynı.")
        except ValueError as e:
            st.error(f"Giriş okunamadı: {e}")


# =============================================================================
# 2. ÖZDEĞERLER: ADAYLARI λ YERİNE KOYMAK
# =============================================================================

def ozdegerler():
    formuller(r"\lambda_1 + \lambda_2 + \dots + \lambda_n = a_{11} + a_{22} + \dots + a_{nn} = \mathrm{iz}(A),\qquad "
              r"\lambda_1 \cdot \lambda_2 \cdots \lambda_n = \det A")
    c1, c2 = st.columns([1.15, 1])
    with c1:
        st.markdown("#### 💻 Kod")
        kod(ozdeger_sagla, "Özdeğer sağlaması")
        satir_satir("Özdeğerleri topla, köşegeni topla: eşit mi?",
                    "Özdeğerleri çarp, det A'yı bul: eşit mi?")
    with c2:
        dene_basligi()
        try:
            A = matris_kutusu("Matris A", SORU1, "alg_o_A")
            if not A.kare_mi():
                raise ValueError("kare matris girilmeli")
            kokler, kalan = carpanlari(karakteristik_polinom(A))
            if kokler:
                formul(r"\Delta_A(\lambda) = " + carpanli_yazi(kokler, kalan) + r" = 0 \;\Rightarrow\; \text{Ç} = \{"
                       + r",\; ".join(L(r) for r in sorted(kokler)) + r"\}")
            ozd = [r for r, m in kokler.items() for _ in range(m)]
            if len(ozd) == A.satir_sayisi:
                ozdeger_sagla(A, ozd)
            else:
                st.warning("Rasyonel olmayan kökler de var (√ ya da karmaşık); sağlama bu kökler olmadan yapılamaz.")
        except ValueError as e:
            st.error(f"Giriş okunamadı: {e}")


# =============================================================================
# 3. ÖZVEKTÖRLER (GAUSS-JORDAN)
# =============================================================================

def ozvektorler_sekme():
    fikir("""
    (λI − A)X = 0 sistemini **satır işlemleriyle** çözüyoruz: pivot seç → 1 yap → sütunu sıfırla.
    """)
    formuller(r"R_i \to R_i - f\,R_p \quad(\text{pivot sütununu sıfırla}),\qquad "
              r"x_{\text{pivot}} = -\sum_{s\,\in\,\text{serbest}} R_{i s}\, x_s")
    c1, c2 = st.columns([1.15, 1])
    with c1:
        st.markdown("#### 💻 Kod")
        kod(ozvektorler, "Özvektörler: λ yerine özdeğeri koyma (3. satır)")
        kod(satir_indirge, "Gauss-Jordan (her adımı kaydederek)")
        satir_satir('Pivot: önce 1 ya da −1.', 'Pivotu 1 yap, sütundaki diğer elemanları sıfırla.', 'Pivotsuz sütun = serbest değişken → 1 verip özvektörü oku.', 'Aynı fonksiyon ters matris için de: [A | I] → [I | A⁻¹].')
    with c2:
        dene_basligi("A matrisini yaz. Program özdeğerleri bulur ve **her özdeğer için** λI − A'yı kurup "
                     "λ yerine o özdeğeri koyar, adım adım çözer.")
        try:
            A = matris_kutusu("Matris A", SORU1, "alg_g_A")
            if not A.kare_mi():
                raise ValueError("kare matris girilmeli")
            kokler, kalan = carpanlari(karakteristik_polinom(A))
            if not kokler:
                st.warning("Rasyonel özdeğer yok (√ ya da karmaşık); adım adım özvektör gösterilemiyor.")
            else:
                formul(r"\text{Ç} = \{" + r",\; ".join(L(r) for r in sorted(kokler)) + r"\}")
                vektorler, kosegen = [], []
                for l in sorted(kokler):                     # her özdeğer için ayrı ayrı
                    vs = ozvektor_goster(A, l, len(vektorler) + 1)
                    vektorler += vs
                    kosegen += [l] * len(vs)
                # P ve D: özvektörler P'nin sütunları, özdeğerler aynı sırayla D'nin köşegeninde
                st.markdown("#### P ve D")
                if len(vektorler) == A.satir_sayisi:
                    P, D = Matris.sutunlardan(vektorler), Matris.kosegen(kosegen)
                    st.markdown("Özvektörler **P'nin sütunları**, özdeğerler **aynı sırayla** D'nin köşegeninde:")
                    formul("P = [P_1\\; P_2\\; \\cdots] = " + L(P) + r",\qquad D = " + L(D))
                    sagla(A * P == P * D, "$AP = PD$ (her sütunda $AP_i = \\lambda_i P_i$).")
                else:
                    st.warning(f"Toplam {len(vektorler)} bağımsız özvektör var, {A.satir_sayisi} gerekiyor → "
                               "P kurulamaz, A köşegenleşmez.")
                if not kalan.sabit_mi():
                    st.warning("Rasyonel olmayan özdeğerler de var; onların özvektörleri gösterilmiyor.")
        except ValueError as e:
            st.error(f"Giriş okunamadı: {e}")
    with st.expander("🧪 Ters matrisi dene ([A | I] → [I | A⁻¹], adım adım)"):
        formul(r"\text{Ters matris: } [\,A \mid I\,] \;\xrightarrow{\text{Gauss-Jordan}}\; [\,I \mid A^{-1}\,]")
        try:
            B = matris_kutusu("Matris", "3 4 1\n1 1 0\n1 0 1", "alg_g_ters")
            if not B.kare_mi():
                st.warning("Kare matris girilmeli.")
            else:
                ters_goster(B, "A")
        except ValueError as e:
            st.error(f"Giriş okunamadı: {e}")
    with st.expander("🧪 Bir vektör özvektör mü?"):
        ozvektor_mu_dene()


# =============================================================================
# 4. SİMETRİK Mİ? (GRAM-SCHMIDT)
# =============================================================================

def simetrik_sekme():
    fikir("""
    **A = Aᵀ mi?** Simetrikse farklı özdeğerlerin özvektörleri zaten diktir; aynı özdeğerinkiler **Gram-Schmidt** ile
    dikleştirilir, sonra birim yapılır → **Q**, ve Q⁻¹ = Qᵀ. Simetrik değilse P⁻¹ Gauss-Jordan ile hesaplanır.
    """)
    c1, c2 = st.columns([1.15, 1])
    with c1:
        st.markdown("#### 💻 Kod")
        kod(simetrik_mi, "1) Simetrik mi?  (aᵢⱼ = aⱼᵢ)")
        kod(dik_mi, "2) Özvektörler dik mi?  (iç çarpım = 0)")
        kod(gs_adimi, "3) Dik değilse: Gram-Schmidt'in bir adımı")
        kod(birim_yap, "4) Birim vektör → Q'nun sütunları")
        satir_satir('Simetrik değilse P⁻¹ Gauss-Jordan ile; simetrikse devam.',
                    'Farklı özdeğerlerin özvektörleri zaten dik (iç çarpım 0).',
                    'Aynı özdeğerin özvektörleri dik değilse Gram-Schmidt: önceki yönlerdeki parçayı çıkar.',
                    'Her vektörü uzunluğuna böl → Q; Q⁻¹ = Qᵀ.')
    with c2:
        dene_basligi("Matris simetrik mi?")
        try:
            A = matris_kutusu("Matris A", SORU1, "alg_s_A")
            st.caption("Varsayılan Soru 1 matrisi. Simetrik örnek için: 3 2 4 / 2 0 2 / 4 2 3")
            formul("A = " + L(A) + r",\qquad A^T = " + L(A.T))
            simetrik, yer = simetrik_mi(A)
            if not simetrik:
                i, j = yer
                st.warning(f"$a_{{{i+1}{j+1}}} = {L(A[i, j])}$, $a_{{{j+1}{i+1}}} = {L(A[j, i])}$: eşit değil → "
                           "simetrik **değil**. $Q^T$ kısayolu yok, $P^{-1}$ hesaplanacak (Gauss-Jordan).")
            else:
                sagla(True, "Köşegene göre karşılıklı bütün elemanlar eşit ($a_{ij} = a_{ji}$) → $A = A^T$, **simetrik**.")
                kokler, _ = carpanlari(karakteristik_polinom(A))
                vs, lams = [], []
                for l in sorted(kokler):
                    for v in ozvektorler(A, l):
                        vs.append(v)
                        lams.append(l)
                formul(r",\quad ".join(f"\\lambda = {L(l)}:\\; P_{{{k+1}}} = {L(v)}" for k, (l, v) in enumerate(zip(lams, vs))))
                st.markdown("**Özvektörler dik mi?** (iç çarpım = 0)")
                for a in range(len(vs)):
                    for b in range(a + 1, len(vs)):
                        d = ic_carpim_degeri(vs[a], vs[b])
                        ayni = lams[a] == lams[b]
                        not_ = "aynı özdeğer" if ayni else "farklı özdeğer"
                        sonuc = "dik ✅" if dik_mi(vs[a], vs[b]) else ("dik değil → Gram-Schmidt" if ayni else "dik değil ❌")
                        st.markdown(f"- $\\langle P_{{{a+1}}}, P_{{{b+1}}}\\rangle = {L(d)}$ ({not_}): {sonuc}")
        except ValueError as e:
            st.error(f"Giriş okunamadı: {e}")
    st.markdown("#### 🧪 Vektörlerle Gram-Schmidt dene")
    vektor_dene()
    with st.expander("📜 Teorem 6.2.1: simetrik matriste özvektörler neden dik? (ispat ve sayısal kontrol)"):
        teorem_dene()


# =============================================================================
# 5. KÖŞEGENLEŞTİRME (ANA ALGORİTMA)
# =============================================================================

def ana_algoritma():
    fikir("""
    Bütün parçaları birleştiren **25 satır**. Ekrandaki adım adım çözüm aynı adımları yazarak yapar.
    """)
    formuller(r"\textbf{1) } \det(\lambda I - A)\;\to\;\textbf{2) } \lambda_i\;\to\;\textbf{3) } (\lambda_i I - A)X = 0"
              r"\;\to\;\textbf{4) } \text{geometrik} = \text{cebirsel?}\;\to\;\textbf{5) } P^{-1}AP = D")
    c1, c2 = st.columns([1.15, 1])
    with c1:
        st.markdown("#### 💻 Kod")
        kod(kosegenlestir_sade, "Köşegenleştirmenin sade hâli")
        satir_satir('Adım 1–2: polinom ve kökler.', 'Adım 3–4: özvektörler; az çıkarsa köşegenleşmez.', 'Adım 5: P ve D; sonda P⁻¹AP = D kontrolü.')
        kod(ters, "P⁻¹: [P | I] → [I | P⁻¹]")
        satir_satir('P\'nin yanına I yazılır.', 'Gauss-Jordan ile sol taraf I yapılır.', 'Sağda kalan P⁻¹. Sol I olmazsa tersi yok.',
                    'Bonus: A⁻¹ = P D⁻¹ P⁻¹ (D⁻¹: köşegende 1/λ).')
    with c2:
        dene_basligi("Sonuç: P, D, P⁻¹ (adım adım) ve A⁻¹:")
        try:
            A = matris_kutusu("Matris A", SORU1, "alg_a_A")
            if not A.kare_mi():
                raise ValueError("kare matris girilmeli")
            sonuc = kosegenlestir_sade(A)
            if sonuc is None:
                st.warning("Köşegenleşmiyor ya da özdeğerler rasyonel değil. Ayrıntı için aşağıdaki adım adım çözüme bak.")
            else:
                P, D = sonuc
                formul("P = " + L(P) + r",\qquad D = " + L(D))
                Pinv = ters_goster(P, "P")
                sagla(Pinv * A * P == D, "$P^{-1}AP = D$")
                if any(D[i, i] == 0 for i in range(D.satir_sayisi)):
                    st.info("0 bir özdeğer → A⁻¹ yok.")
                else:
                    Dinv = Matris.kosegen([1 / D[i, i] for i in range(D.satir_sayisi)])
                    Ainv = P * Dinv * Pinv
                    formul(r"A^{-1} = P\,D^{-1}\,P^{-1},\qquad D^{-1} = " + L(Dinv) + r"\quad(\text{köşegende } 1/\lambda)")
                    formul(r"A^{-1} = " + L(Ainv))
                    sagla(A * Ainv == Matris.birim(A.satir_sayisi), "$A\\,A^{-1} = I$")
        except ValueError as e:
            st.error(f"Giriş okunamadı: {e}")


# =============================================================================
# 6. UYGULAMALAR
# =============================================================================

def uygulamalar():
    fikir("""
    D köşegen olduğu için **Aᵏ = PDᵏP⁻¹** kolay; X' = AX çözümü e^(λt)'lerin toplamı.
    """)
    formuller(r"A^k = P\,D^k\,P^{-1},\qquad D^k = \mathrm{diag}(\lambda_1^k, \dots, \lambda_n^k)",
              r"\frac{d}{dt}\,c\,e^{\lambda t} = \lambda\,c\,e^{\lambda t},\qquad X = PY,\;\; y_i = c_i e^{\lambda_i t}")
    c1, c2 = st.columns([1.15, 1])
    with c1:
        st.markdown("#### 💻 Kod")
        kod(UstelToplam.turev, "Türev")
        satir_satir('Her terim: katsayı · e^(λt).', 'Türev = katsayıyı λ ile çarpmak.')
    with c2:
        dene_basligi("Aᵏ'yı formülle bulup doğrudan çarpımla karşılaştır:")
        try:
            A = matris_kutusu("Matris A", "2 -1 1\n-2 2 -3\n-2 -2 1", "alg_u_A")
            k = int(st.number_input("k", min_value=0, max_value=30, value=5, key="alg_u_k"))
            sonuc = kosegenlestir_sade(A) if A.kare_mi() else None
            if sonuc is None:
                st.warning("Bu matris köşegenleşmiyor (ya da özdeğerler rasyonel değil); formül kurulamaz.")
            else:
                P, D = sonuc
                Dk = Matris.kosegen([UstelToplam.terim(D[i, i]) for i in range(D.satir_sayisi)])
                Ak = P * Dk * ters(P)
                formul("A^k = " + kuvvet_matrisi_yazi(Ak))
                Ak_sayi = k_icin(Ak, k)
                formul(f"A^{{{k}}} = " + L(Ak_sayi))
                sagla(Ak_sayi == A ** k, f"Formülle bulunan $A^{{{k}}}$, A'yı {k} kez çarpmakla aynı.")
        except ValueError as e:
            st.error(f"Giriş okunamadı: {e}")


# =============================================================================
# SAYFA
# =============================================================================

SEKMELER = [
    ("0 · Genel bakış", genel_bakis),
    ("1 · Karakteristik polinom", karakteristik),
    ("2 · Özdeğerler", ozdegerler),
    ("3 · Özvektörler", ozvektorler_sekme),
    ("4 · Simetrik mi?", simetrik_sekme),
    ("5 · Köşegenleştirme", ana_algoritma),
    ("6 · Kendin dene", kendin_dene),
]


def goster():
    sayfa_basligi("Algoritma ve kod",
                  "Kütüphanesiz: her adımın fikri, formülü, gerçek kodu ve deneme kutusu. Soldan sağa sırayla anlat.")
    for sekme, (_, fonk) in zip(st.tabs([ad for ad, _ in SEKMELER]), SEKMELER):
        with sekme:
            fonk()
