"""ALGORİTMA VE KOD sayfası: kodu hiç açmadan anlatmak için.

Her sekme algoritmanın bir parçasıdır ve aynı düzende ilerler:
    Fikir → Formül → Kod (gerçek dosyadan otomatik alınır) → Satır satır → Dene
Kod parçaları inspect.getsource ile doğrudan çekirdek dosyalarından okunur; kod değişirse
bu sayfa da kendiliğinden güncellenir.
"""

import inspect
import re
import textwrap
from fractions import Fraction
from pathlib import Path

import streamlit as st

from cekirdek.giris import matris_oku
from cekirdek.kosegenlestirme import (
    ayrisim_goster, carpan_ayirarak_indir, carpanlari, gs_adimi, karakteristik_matris, karakteristik_polinom,
    kosegenlestir_sade, ozdeger_adaylari, ozvektor_goster, ozvektorler, ters_goster,
)
from cekirdek.latex import L, carpanli_yazi
from cekirdek.matris import Matris
from cekirdek.polinom import Polinom
from cekirdek.satir_indirgeme import satir_indirge, ters
from cekirdek.sayilar import sayi_oku
from cekirdek.sunum import formul, sagla, sayfa_basligi
from cekirdek.uygulamalar import k_icin, kuvvet_matrisi_yazi
from cekirdek.ustel import UstelToplam
from sayfalar.ispat import kendi_matris_dene, ozvektor_mu_dene, teorem_dene, vektor_dene

KOK = Path(__file__).resolve().parent.parent
SORU1 = "4 -12 -3\n1 -3 -1\n1 -4 0"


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
    """Fonksiyonun/sınıf metodunun GERÇEK kaynak kodunu gösterir."""
    kaynak = textwrap.dedent(inspect.getsource(nesne))
    dosya = Path(inspect.getsourcefile(nesne)).resolve().relative_to(KOK).as_posix()
    satir = inspect.getsourcelines(nesne)[1]
    if baslik:
        st.markdown(f"**{baslik}**")
    st.caption(f"📄 `{dosya}`, {satir}. satır · gerçek koddan otomatik alındı")
    try:
        st.code(kaynak, language="python", line_numbers=True, wrap_lines=True)   # uzun satırlar alta kayar
    except TypeError:
        st.code(kaynak, language="python", line_numbers=True)                    # eski Streamlit sürümü


def satir_satir(*maddeler):
    st.markdown("#### 🔎 Kısaca\n" + "\n".join(f"{i}. {m}" for i, m in enumerate(maddeler, 1)))


def dene_basligi(metin=""):
    st.markdown("#### 🧪 Dene" + (f"\n{metin}" if metin else ""))


def matris_kutusu(etiket, varsayilan, anahtar, yukseklik=110):
    return matris_oku(st.text_area(etiket, varsayilan, height=yukseklik, key=anahtar))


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
    fikir("""
    Köşegenleştirmeyi **hazır kütüphane olmadan** yaptık. Her sekme bir adım: fikir → formül → kod → dene.
    """)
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

    st.markdown("#### 📦 Kullanılan kütüphaneler (koddaki import satırları otomatik tarandı)")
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
    kullanilan_yasak = [y for y in YASAK if y in bulunan]
    sagla(not kullanilan_yasak,
          "Hesap için hiçbir hazır matematik kütüphanesi yok (" + ", ".join(f"`{y}`" for y in YASAK) + " kodda geçmiyor).")



# =============================================================================
# 1. KARAKTERİSTİK POLİNOM (satır işlemleri, (λ - r) çarpanını dışarı alarak)
# =============================================================================

def karakteristik():
    fikir("""
    λ³'lü polinomu hiç açmıyoruz. **λ = r koyunca matris tekil oluyorsa** satırlar arasında bir bağıntı vardır
    (ör. R₁ − 3R₂ = 0). Aynı satır işlemini λ'lı matriste yapınca o satırın bütün elemanları **(λ − r)'nin katı** olur
    → (λ − r)'yi determinanttan **dışarı alırız**. Kalan sabit satırla altı sıfırlanır; tekrar edilir.
    Sonuç doğrudan çarpanlarıyla çıkar: **(λ + 1)(λ − 1)²**.
    """)
    formuller(r"\lambda = r:\;\; y_1R_1 + y_2R_2 + \dots = 0 \;\Rightarrow\; R_k \to R_k + \textstyle\sum y_iR_i"
              r"\;\Rightarrow\; R_k = (\lambda - r)\cdot(\text{sabitler})",
              r"\det(\dots) = (\lambda - r)\,\det(\dots),\qquad "
              r"R_i \leftrightarrow R_j:\ \text{işaret değişir},\qquad R_i \to R_i + kR_j:\ \text{değişmez}")
    c1, c2 = st.columns([1.15, 1])
    with c1:
        st.markdown("#### 💻 Kod")
        kod(karakteristik_matris, "λI − A (işaretlerin değiştiği yer)")
        kod(carpan_ayirarak_indir, "Satır işlemleriyle (λ − r) çarpanını dışarı alma")
        satir_satir("Adayları λ yerine koy; blok tekil mi? (det = 0)",
                    "Tekilse satır bağıntısını bul: yᵀ·M(r) = 0.",
                    "Rₖ → Rₖ + Σ yᵢRᵢ → satır (λ − r)'nin katı → dışarı al.",
                    "Sabit satırı pivot yap, altını sıfırla (elemanlar 1. derece kalır).",
                    "Satır/sütun değiştirince işaret değişir. Sonda: işaret · çarpanlar · köşegen.")
    with c2:
        dene_basligi("Matrisi yaz; satır işlemlerini ve çarpanları görelim.")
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
    fikir("""
    **Rasyonel kök teoremi:** tam sayılı matriste özdeğerler **det A'nın bölenleri** arasındadır.
    Her aday r için **rI − A tekil mi** (det = 0) diye bakarız; tekilse r bir özdeğerdir.
    Polinomu açmaya gerek yok.
    """)
    formuller(r"\Delta(\lambda) = \lambda^n + \dots + (-1)^n\det A \;\Rightarrow\; \lambda = r \in \mathbb{Z},\;\; r \mid \det A",
              r"\det(rI - A) = 0 \;\Longleftrightarrow\; r \text{ özdeğer}")
    c1, c2 = st.columns([1.15, 1])
    with c1:
        st.markdown("#### 💻 Kod")
        kod(ozdeger_adaylari, "Özdeğer adayları")
        satir_satir("Kesirli eleman varsa d ile çarp (dA tam sayılı).",
                    "Adaylar: det(dA)'nın bölenleri / d (det = 0 ise 0 da aday).",
                    "Her aday için det(rI − A) = 0 mı? Evetse özdeğer.",
                    "Kaç kez olduğu: (λ − r) kaç kez dışarı alındı.")
    with c2:
        dene_basligi()
        try:
            A = matris_kutusu("Matris A", SORU1, "alg_o_A")
            if not A.kare_mi():
                raise ValueError("kare matris girilmeli")
            n = A.satir_sayisi
            adaylar = ozdeger_adaylari(A)
            formul(r"\det A = " + L(A.det()) + r"\;\Rightarrow\;\text{adaylar: } "
                   + r",\; ".join(L(a) for a in adaylar[:20]) + (r",\dots" if len(adaylar) > 20 else ""))
            satirlar = "| aday r | det(rI − A) | özdeğer mi? |\n|:-:|:-:|:-:|\n"
            for r in adaylar[:30]:
                d = (Matris.birim(n) * r - A).det()
                satirlar += f"| ${L(r, False)}$ | ${L(d, False)}$ | {'✅' if d == 0 else ''} |\n"
            st.markdown(satirlar + ("\n*(ilk 30 aday gösterildi)*" if len(adaylar) > 30 else ""))
            kokler, kalan = carpanlari(karakteristik_polinom(A))
            if kokler:
                formul(r"\Delta_A(\lambda) = " + carpanli_yazi(kokler, kalan) + r" = 0 \;\Rightarrow\; \text{Ç} = \{"
                       + r",\; ".join(L(r) for r in sorted(kokler)) + r"\}\qquad ("
                       + r",\; ".join(f"{L(r)}: {m}\\text{{ kez}}" for r, m in sorted(kokler.items())) + ")")
            if not kalan.sabit_mi():
                st.warning("Rasyonel olmayan kökler de var (√ ya da karmaşık).")
            ozd = [r for r, m in kokler.items() for _ in range(m)]
            if len(ozd) == n:
                sagla(sum(ozd) == A.iz(), f"Özdeğerler toplamı $= {L(sum(ozd))} = \\mathrm{{iz}}(A)$")
                carpim = Fraction(1)
                for r in ozd:
                    carpim *= r
                sagla(carpim == A.det(), f"Özdeğerler çarpımı $= {L(carpim)} = \\det A$")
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
              r"x_{\text{pivot}} = -\sum_{s\,\in\,\text{serbest}} R_{i s}\, x_s",
              r"\text{Ters matris: } [\,A \mid I\,] \;\xrightarrow{\text{Gauss-Jordan}}\; [\,I \mid A^{-1}\,]")
    c1, c2 = st.columns([1.15, 1])
    with c1:
        st.markdown("#### 💻 Kod")
        kod(satir_indirge, "Gauss-Jordan (her adımı kaydederek)")
        satir_satir('Pivot: önce 1 ya da −1.', 'Pivotu 1 yap, sütundaki diğer elemanları sıfırla.', 'Pivotsuz sütun = serbest değişken → 1 verip özvektörü oku.', 'Aynı fonksiyon ters matris için de: [A | I] → [I | A⁻¹].')
        kod(ozvektorler, "Özvektörler")
    with c2:
        dene_basligi("Matrisi ve bir özdeğeri yaz; adımları ve özvektörü görelim.")
        try:
            A = matris_kutusu("Matris A", SORU1, "alg_g_A")
            l = sayi_oku(st.text_input("Özdeğer λ", "1", key="alg_g_l"))
            if (Matris.birim(A.satir_sayisi) * l - A).det() != 0:
                st.warning(f"det(λI − A) ≠ 0 → λ = {l} bir özdeğer değil; sistemin tek çözümü X = 0.")
            else:
                ozvektor_goster(A, l, 1)
        except ValueError as e:
            st.error(f"Giriş okunamadı: {e}")
    with st.expander("🧪 Ters matrisi dene ([A | I] → [I | A⁻¹], adım adım)"):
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

def simetrik_mi():
    fikir("""
    **A = Aᵀ mi?** Simetrikse farklı özdeğerlerin özvektörleri zaten diktir; aynı özdeğerinkiler **Gram-Schmidt** ile
    dikleştirilir, sonra birim yapılır → **Q**, ve Q⁻¹ = Qᵀ. Simetrik değilse P⁻¹ Gauss-Jordan ile hesaplanır.
    """)
    formuller(r"A = A^T \;\Rightarrow\; Q^TAQ = D,\qquad A \ne A^T \;\Rightarrow\; P^{-1}AP = D",
              r"Q_k = P_k - \sum_{j<k} \frac{\langle P_k, Q_j\rangle}{\langle Q_j, Q_j\rangle}\,Q_j,\qquad "
              r"\|v\| = \sqrt{\langle v, v\rangle},\qquad u = \frac{v}{\|v\|}",
              r"\sqrt{\tfrac{a}{b}} = \frac{\sqrt{ab}}{b},\qquad \sqrt{12} = \sqrt{4\cdot 3} = 2\sqrt{3}")
    c1, c2 = st.columns([1.15, 1])
    with c1:
        st.markdown("#### 💻 Kod")
        kod(gs_adimi, "Gram-Schmidt'in bir adımı")
        satir_satir('Önceki her vektör yönündeki parçayı çıkar.', 'Kalan vektör hepsine dik.', '√5, 3√2 gibi uzunluklar ondalığa çevrilmeden tutulur → QᵀQ tam I.')
    with c2:
        dene_basligi("Matris simetrik mi?")
        try:
            A = matris_kutusu("Matris A", "3 2 4\n2 0 2\n4 2 3", "alg_s_A")
            formul("A = " + L(A) + r",\qquad A^T = " + L(A.T))
            if A == A.T:
                sagla(True, "$A = A^T$ → **simetrik**: özvektörler dik yapılır, $Q^{-1} = Q^T$.")
            else:
                st.warning("$A \\ne A^T$ → simetrik **değil**: $P^{-1}$ Gauss-Jordan ile hesaplanır.")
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
    st.markdown("#### 🧪 Adım adım tam çözüm (tüm sağlamalarla)")
    kendi_matris_dene()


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
    ("4 · Simetrik mi?", simetrik_mi),
    ("5 · Köşegenleştirme", ana_algoritma),
    ("6 · Uygulamalar", uygulamalar),
]


def goster():
    sayfa_basligi("Algoritma ve kod",
                  "Kütüphanesiz: her adımın fikri, formülü, gerçek kodu ve deneme kutusu. Soldan sağa sırayla anlat.")
    for sekme, (_, fonk) in zip(st.tabs([ad for ad, _ in SEKMELER]), SEKMELER):
        with sekme:
            fonk()
