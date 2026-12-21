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

from cekirdek.giris import matris_oku, satir_bol
from cekirdek.kosegenlestirme import (
    gs_adimi, karakteristik_matris, karakteristik_polinom, kosegenlestir_sade, ozvektor_goster, ozvektorler,
)
from cekirdek.latex import L, carpanli_yazi, polinom_yazi
from cekirdek.matris import Matris
from cekirdek.polinom import Polinom, bol, rasyonel_kokler
from cekirdek.satir_indirgeme import satir_indirge, sifir_uzayi, ters
from cekirdek.sayilar import Kok, ekok_listesi, karekok_ayir, sayi_oku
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
    st.markdown("#### 🔎 Satır satır\n" + "\n".join(f"{i}. {m}" for i, m in enumerate(maddeler, 1)))


def soyle(metin):
    st.info("🎤 **Anlatırken:** " + metin)


def dene_basligi(metin=""):
    st.markdown("#### 🧪 Dene" + (f"\n{metin}" if metin else ""))


def matris_kutusu(etiket, varsayilan, anahtar, yukseklik=110):
    return matris_oku(st.text_area(etiket, varsayilan, height=yukseklik, key=anahtar))


def katsayi_kutusu(etiket, varsayilan, anahtar):
    """Katsayılar yüksek dereceden düşüğe yazılır: '1 -3 2' → λ² - 3λ + 2"""
    metin = st.text_input(etiket, varsayilan, key=anahtar, help="Yüksek dereceden düşüğe: 1 -3 2 → λ² − 3λ + 2")
    return Polinom(list(reversed(satir_bol(metin))))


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
    Bu sayfa köşegenleştirme algoritmasını **temelden üste** anlatır. Önce küçük yapı taşlarını yazdık
    (kesir, polinom, matris), sonra onları birleştirip algoritmayı kurduk. Her sekmede sırayla
    **fikir → formül → gerçek kod → satır satır açıklama → dene** var.
    """)
    formuller(r"P^{-1}AP = D \qquad (\text{P: özvektörler},\; D: \text{özdeğerler})")
    st.markdown("#### 🗺️ Algoritmanın akışı")
    akis = """
    digraph {
      rankdir=LR; bgcolor="transparent";
      node [shape=box, style="rounded,filled", fillcolor="#FFFDF5", color="#1E40AF", fontname="Helvetica", fontsize=11];
      edge [color="#64748B"];
      A [label="A matrisi"];
      K [label="1. λI − A\\ndeterminant → polinom"];
      O [label="2. Özdeğerler\\nrasyonel kök teoremi"];
      V [label="3. Özvektörler\\nGauss-Jordan"];
      C [label="4. Katlılık\\nkontrolü"];
      S [label="Simetrik mi?", shape=diamond];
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

    st.markdown("#### 🧱 Kendi yazdığımız dosyalar (anlatım sırası)")
    st.markdown("""
| Sekme | Dosya | İçinde ne var |
|:-:|---|---|
| 1 | `cekirdek/sayilar.py` | sayı okuma, kesir, karekök ayırma, `Kok` sınıfı (c·√m) |
| 2 | `cekirdek/polinom.py` | `Polinom` sınıfı, uzun bölme, ebob, rasyonel kök teoremi |
| 3 | `cekirdek/matris.py` | `Matris` sınıfı, çarpım, transpoz, iz, determinant |
| 4–5 | `cekirdek/kosegenlestirme.py` | karakteristik polinom, özdeğerler, ana algoritma |
| 6 | `cekirdek/satir_indirgeme.py` | Gauss-Jordan, sıfır uzayı (özvektörler), rank, ters matris |
| 7 | `cekirdek/kosegenlestirme.py` | Gram-Schmidt, normalizasyon |
| 9 | `cekirdek/ustel.py`, `uygulamalar.py` | e^(λt) ve λᵏ toplamları, Aᵏ, X' = AX |
| – | `latex.py`, `sunum.py` | sadece ekrana yazma (formüller, renkler) |
""")
    soyle("Hazır kütüphane kullanmadığımız için önce bir matris sınıfı, bir polinom sınıfı yazdık. "
          "Matris sınıfı elemanların sadece toplanıp çarpılabilmesini istiyor; bu yüzden aynı kod "
          "hem sayılarla hem de λ'lı polinomlarla çalışıyor.")


# =============================================================================
# 1. KESİRLER
# =============================================================================

def kesirler():
    fikir("""
    Bilgisayar ondalık sayıları **yaklaşık** tutar: `0.1 + 0.2 = 0.30000000000000004`. Matris işlemlerinde bu
    küçük hatalar birikir; 0 çıkması gereken yerde `1e-16` çıkar ve "P⁻¹AP köşegen mi?" kontrolü bozulur.
    Bu yüzden her sayıyı **kesir** olarak (pay ve payda tam sayı) tutuyoruz. Python'un kendi içinde gelen
    `fractions.Fraction` bunu yapar; dışarıdan bir şey kurmaya gerek yok.
    """)
    formuller(r"\frac{a}{b} + \frac{c}{d} = \frac{ad + bc}{bd},\qquad "
              r"\frac{a}{b}\cdot\frac{c}{d} = \frac{ac}{bd},\qquad \frac{6}{8} = \frac{3}{4}\;(\text{ebob ile sadeleşir})")
    c1, c2 = st.columns([1.15, 1])
    with c1:
        st.markdown("#### 💻 Kod")
        kod(sayi_oku, "Kullanıcının yazdığı sayıyı okumak")
        satir_satir(
            "Yazılan metnin başındaki/sonundaki boşluklar atılır, `−` işareti `-` yapılır.",
            "`√` yazıldıysa kabul edilmez (bu sürüm kesirle çalışıyor).",
            "`Fraction('1/2')`, `Fraction('0.25')` → tam kesir: 0.25 otomatik olarak 1/4 olur.",
            "Sayı değilse anlaşılır bir hata mesajı verilir.")
        soyle("Bütün hesaplar kesirle yapıldığı için sonuçlar defterdeki gibi çıkıyor ve sağlamalar "
              "'yaklaşık' değil, tam olarak sıfır veriyor.")
    with c2:
        dene_basligi("İki sayı yaz (`1/3`, `-2`, `0.25` gibi).")
        try:
            a = sayi_oku(st.text_input("a", "1/3", key="alg_k_a"))
            b = sayi_oku(st.text_input("b", "1/6", key="alg_k_b"))
            islem = st.radio("İşlem", ["+", "−", "×", "÷"], horizontal=True, key="alg_k_op")
            if islem == "÷" and b == 0:
                raise ValueError("sıfıra bölme")
            sonuc = {"+": a + b, "−": a - b, "×": a * b, "÷": a / b if b else 0}[islem]
            ondalik = {"+": float(a) + float(b), "−": float(a) - float(b), "×": float(a) * float(b),
                       "÷": float(a) / float(b) if b else 0}[islem]
            op = {"+": "+", "−": "-", "×": r"\cdot", "÷": r"\div"}[islem]
            formul(f"{L(a)} {op} {L(b)} = {L(sonuc)}")
            st.markdown(f"Kesirle: **`{sonuc}`** · ondalıkla (float): `{ondalik!r}`")
            st.divider()
            st.markdown("**Klasik örnek:**")
            st.markdown(f"- float: `0.1 + 0.2 = {0.1 + 0.2!r}` → `== 0.3` mü? **{0.1 + 0.2 == 0.3}**")
            st.markdown(f"- Fraction: `1/10 + 2/10 = {Fraction(1, 10) + Fraction(2, 10)}` → `== 3/10` mu? "
                        f"**{Fraction(1, 10) + Fraction(2, 10) == Fraction(3, 10)}**")
        except ValueError as e:
            st.error(f"Giriş okunamadı: {e}")


# =============================================================================
# 2. POLİNOM
# =============================================================================

def polinomlar():
    fikir("""
    Karakteristik polinom için λ'lı ifadelerle işlem yapmamız gerekiyor. Polinomu **katsayı listesi** olarak
    tutuyoruz: `[a₀, a₁, a₂]` = a₀ + a₁λ + a₂λ². Toplamada aynı dereceli katsayılar toplanır; çarpmada her terim
    her terimle çarpılır ve λⁱ·λʲ = λ^(i+j) olduğu için sonuç **i+j** numaralı yere eklenir.
    """)
    formuller(r"\Big(\sum_i a_i\lambda^i\Big)\Big(\sum_j b_j\lambda^j\Big) = \sum_{i,j} a_i b_j\,\lambda^{i+j}",
              r"p(x) = a_0 + x\big(a_1 + x(a_2 + \cdots)\big) \qquad (\text{Horner: değer hesabı})")
    c1, c2 = st.columns([1.15, 1])
    with c1:
        st.markdown("#### 💻 Kod")
        kod(Polinom.__mul__, "Polinom çarpımı")
        satir_satir(
            "Çarpılan şey sayı ya da polinom değilse (ör. matris) Python'a 'öbürüne sor' denir.",
            "Sonuç için sıfırlarla dolu bir liste açılır; uzunluğu iki polinomun terim sayılarından bir eksik.",
            "İç içe iki döngü: i. katsayı ile j. katsayı çarpılır, **i+j** numaralı yere eklenir.",
            "Sonuç yeni bir Polinom olarak döner (baştaki sıfırlar kurucu fonksiyonda atılır).")
        kod(Polinom.deger, "Değer hesabı (Horner)")
        soyle("Python'da `*` işaretini kendi sınıfımız için `__mul__` ile tanımladık; böylece kodun geri kalanında "
              "`p * q` yazmak yetiyor, tıpkı sayılardaki gibi.")
    with c2:
        dene_basligi()
        try:
            p = katsayi_kutusu("p(λ) katsayıları", "1 -3 2", "alg_p_p")
            q = katsayi_kutusu("q(λ) katsayıları", "1 1", "alg_p_q")
            x = sayi_oku(st.text_input("x değeri (p(x) için)", "2", key="alg_p_x"))
            formul(f"p(\\lambda) = {polinom_yazi(p)},\\qquad q(\\lambda) = {polinom_yazi(q)}")
            formul(f"p + q = {polinom_yazi(p + q)}")
            formul(f"p \\cdot q = {polinom_yazi(p * q)}")
            formul(f"p({L(x)}) = {L(p.deger(x))},\\qquad q({L(x)}) = {L(q.deger(x))}")
            sagla((p * q).deger(x) == p.deger(x) * q.deger(x),
                  f"$(p\\cdot q)({L(x)}) = {L((p * q).deger(x))} = p({L(x)})\\cdot q({L(x)})$")
        except ValueError as e:
            st.error(f"Giriş okunamadı: {e}")


# =============================================================================
# 3. MATRİS VE DETERMİNANT
# =============================================================================

def determinant():
    fikir("""
    Matris, satırlardan oluşan bir liste: `[[1, 2], [3, 4]]`. Determinantı **kofaktör açılımıyla** buluyoruz:
    birinci satırdaki her eleman, kendi satırı ve sütunu silinince kalan **küçük matrisin** determinantıyla
    çarpılır; işaretler sırayla + − + −. Küçük matrisin determinantı yine **aynı fonksiyonla** bulunur
    (fonksiyon kendini çağırır); 2×2'ye inince ad − bc kullanılır.
    """)
    formuller(r"\det A = \sum_{j=1}^{n} (-1)^{1+j}\, a_{1j}\, \det M_{1j},\qquad "
              r"\begin{vmatrix} a & b \\ c & d \end{vmatrix} = ad - bc",
              r"(AB)_{ij} = \sum_k a_{ik}\,b_{kj} \qquad (\text{i. satır} \cdot \text{j. sütun})")
    c1, c2 = st.columns([1.15, 1])
    with c1:
        st.markdown("#### 💻 Kod")
        kod(Matris.det, "Determinant")
        satir_satir(
            "Kare değilse hata: determinant sadece kare matriste var.",
            "1×1 ise tek eleman; 2×2 ise doğrudan ad − bc.",
            "Daha büyükse birinci satırdaki her eleman için: eleman 0 ise o terim zaten 0, atla.",
            "İşaret: j çiftse +, tekse − (yani + − + − sırası).",
            "`self.minor(0, j).det()` → 1. satır ve j. sütun silinmiş matrisin determinantı (**kendini çağırıyor**).",
            "Hepsi toplanır.")
        with st.expander("Minör ve matris çarpımı kodu"):
            kod(Matris.minor)
            kod(Matris.__mul__)
        soyle("Bu fonksiyon sadece +, − ve × kullanıyor. O yüzden bir sonraki adımda elemanları polinom olan "
              "λI − A matrisinde de hiç değiştirmeden çalışacak.")
    with c2:
        dene_basligi()
        try:
            A = matris_kutusu("Matris A", "2 1 3\n0 -1 4\n1 2 0", "alg_d_A")
            if not A.kare_mi():
                raise ValueError("kare matris girilmeli")
            formul("A = " + L(A))
            n = A.satir_sayisi
            if n >= 3:
                terimler, degerler = [], []
                for j in range(n):
                    isaret = "+" if j % 2 == 0 else "-"
                    M = A.minor(0, j)
                    terimler.append(f"{isaret if j else ('' if isaret == '+' else '-')} {L(A[0, j])}"
                                    r"\begin{vmatrix}" + r" \\ ".join(" & ".join(L(x, False) for x in s) for s in M.v)
                                    + r"\end{vmatrix}")
                    degerler.append(f"{isaret if j else ('' if isaret == '+' else '-')} {L(A[0, j])}\\cdot({L(M.det())})")
                formul(r"\det A = " + " ".join(terimler))
                formul("= " + " ".join(degerler) + f" = {L(A.det())}")
            else:
                formul(r"\det A = " + L(A.det()))
            sagla(A.T.det() == A.det(), f"$\\det A^T = {L(A.T.det())} = \\det A$")
            sagla((A * A).det() == A.det() ** 2, f"$\\det(A\\cdot A) = {L((A * A).det())} = (\\det A)^2$")
        except ValueError as e:
            st.error(f"Giriş okunamadı: {e}")


# =============================================================================
# 4. KARAKTERİSTİK POLİNOM
# =============================================================================

def karakteristik():
    fikir("""
    λI − A matrisinin elemanları artık sayı değil, **polinom**: köşegende (λ − aᵢᵢ), diğer yerlerde −aᵢⱼ.
    Determinant kodu sadece +, −, × kullandığı için Polinom elemanlarla da **hiç değişmeden** çalışır.
    Ayrı bir "karakteristik polinom algoritması" yazmaya gerek kalmadı: iki satırlık fonksiyon yetti.
    """)
    formuller(r"\Delta_A(\lambda) = \det(\lambda I - A) = \lambda^n - \mathrm{iz}(A)\,\lambda^{n-1} + \cdots + (-1)^n \det A")
    c1, c2 = st.columns([1.15, 1])
    with c1:
        st.markdown("#### 💻 Kod")
        kod(karakteristik_matris, "λI − A matrisi")
        kod(karakteristik_polinom, "det(λI − A)")
        satir_satir(
            "`lam` = λ polinomu (`Polinom([0, 1])`, yani 0 + 1·λ).",
            "i = j (köşegen) ise λ − aᵢᵢ, değilse 0 − aᵢⱼ yazılır; hepsi Polinom türünde.",
            "`.det()` 3. sekmedeki determinant fonksiyonunun aynısı; elemanlar polinom olduğu için sonuç da polinom.")
        soyle("Ders sayfasında 3×3 için 'ortak çarpan' yöntemi de tahtadaki gibi gösteriliyor; "
              "her seferinde bu düz açılımla karşılaştırılıp sağlanıyor.")
    with c2:
        dene_basligi()
        try:
            A = matris_kutusu("Matris A", SORU1, "alg_c_A")
            if not A.kare_mi():
                raise ValueError("kare matris girilmeli")
            M = karakteristik_matris(A)
            p = karakteristik_polinom(A)
            formul(r"\lambda I - A = " + L(M))
            formul(r"\det(\lambda I - A) = " + polinom_yazi(p))
            n = A.satir_sayisi
            sagla(p.k[n - 1] == -A.iz(), f"$\\lambda^{{{n-1}}}$ katsayısı $= {L(p.k[n-1])} = -\\mathrm{{iz}}(A)$")
            sagla(p.deger(0) == (-1) ** n * A.det(), f"$\\Delta(0) = {L(p.deger(0))} = (-1)^{{{n}}}\\det A$")
        except ValueError as e:
            st.error(f"Giriş okunamadı: {e}")


# =============================================================================
# 5. ÖZDEĞERLER: RASYONEL KÖK TEOREMİ
# =============================================================================

def _bolenler(n):
    n = abs(int(n))
    return [d for d in range(1, n + 1) if n % d == 0]


def ozdegerler():
    fikir("""
    Özdeğerler karakteristik polinomun kökleri. Genel bir kök formülü yok, ama **tam katsayılı** bir polinomun
    rasyonel kökleri p/q biçimindedir: **p sabit terimi, q baş katsayıyı böler.** O hâlde sonlu sayıda aday var;
    hepsini deneriz. Kök bulunca polinomu (λ − kök) ile böleriz, küçülen polinomda aramaya devam ederiz
    (katlı kökler böyle yakalanır). Geriye kök çıkmayan bir parça kalırsa özdeğerler rasyonel değildir.
    """)
    formuller(r"a_n\lambda^n + \cdots + a_1\lambda + a_0 = 0,\qquad \lambda = \frac{p}{q}\;\Rightarrow\; p \mid a_0,\;\; q \mid a_n",
              r"p(r) = 0 \;\Rightarrow\; p(\lambda) = (\lambda - r)\,q(\lambda)\qquad(\text{uzun bölme})")
    c1, c2 = st.columns([1.15, 1])
    with c1:
        st.markdown("#### 💻 Kod")
        kod(rasyonel_kokler, "Rasyonel kökleri bulmak")
        satir_satir(
            "`tam_katsayili`: katsayılar kesirliyse paydaların ekoku ile çarpılır (kökler değişmez).",
            "`kok_ekle`: kökü sözlüğe yazar (kaç kez çıktığını sayar) ve polinomu (λ − r) ile böler.",
            "Sabit terim 0 ise λ = 0 köktür; sabit terim sıfırdan farklı olana kadar ayrılır.",
            "Sonra adaylar: sabit terimin bölenleri / baş katsayının bölenleri, artı ve eksi işaretli.",
            "`p.deger(r) == 0` ise kök; bulunca döngü baştan başlar (küçülen polinomda yeniden aranır).",
            "Hiçbir aday kök çıkmayınca durur; kalan polinom da sonuçla birlikte döner.")
        with st.expander("Polinom uzun bölmesi kodu"):
            kod(bol)
        soyle("Ders ve kitaptaki matrislerin hepsinin özdeğerleri tam sayı ya da kesir; bu yöntem hepsini tam buluyor. "
              "√ ya da karmaşık kök çıkarsa uygulama bunu söyleyip duruyor.")
    with c2:
        dene_basligi()
        try:
            kaynak = st.radio("Polinom nereden?", ["Bir matristen", "Katsayıları yazayım"], horizontal=True, key="alg_o_kay")
            if kaynak == "Bir matristen":
                p = karakteristik_polinom(matris_kutusu("Matris A", SORU1, "alg_o_A"))
            else:
                p = katsayi_kutusu("Katsayılar", "2 -3 -11 6", "alg_o_k")
            if p.derece() < 1:
                raise ValueError("en az 1. dereceden polinom girilmeli")
            formul(f"p(\\lambda) = {polinom_yazi(p)}")
            # adaylar (ilk adım için)
            tam = p * ekok_listesi(a.denominator for a in p.k)          # tam katsayılı yap
            sifir_kat = 0
            while tam.derece() >= 1 and tam.k[0] == 0:
                tam = bol(tam, Polinom.lam())[0]
                sifir_kat += 1
            if sifir_kat:
                st.markdown(f"Sabit terim 0 → **λ = 0** kök ({sifir_kat} kez). Kalan: ${polinom_yazi(tam)}$")
            a0, an = tam.k[0], tam.bas_katsayi()
            if tam.derece() >= 1:
                pler, qler = _bolenler(a0), _bolenler(an)
                st.markdown(f"$a_0 = {L(a0)}$ bölenleri: {pler} · $a_n = {L(an)}$ bölenleri: {qler}")
                adaylar = sorted({Fraction(s * pp, qq) for pp in pler for qq in qler for s in (1, -1)})
                satirlar = "| aday r | p(r) | kök mü? |\n|:-:|:-:|:-:|\n"
                for r in adaylar[:40]:
                    v = tam.deger(r)
                    satirlar += f"| ${L(r, False)}$ | ${L(v, False)}$ | {'✅' if v == 0 else ''} |\n"
                st.markdown(satirlar + ("\n*(ilk 40 aday gösterildi)*" if len(adaylar) > 40 else ""))
            kokler, _ = rasyonel_kokler(p)
            urun = Polinom([1])
            for r, m in kokler.items():
                urun = urun * Polinom([-r, 1]) ** m
            kalan = bol(p, urun)[0]
            if kokler:
                formul("p(\\lambda) = " + carpanli_yazi(kokler, kalan))
                formul(r"\text{kökler: } " + r",\; ".join(f"{L(r)}" + (f"\\;(\\times {m})" if m > 1 else "")
                                                          for r, m in sorted(kokler.items())))
            if not kalan.sabit_mi():
                st.warning(f"Rasyonel kökü olmayan parça kaldı: ${polinom_yazi(kalan)}$ → kalan kökler √ ya da karmaşık.")
            sagla(urun * kalan == p, "Çarpanlar geri çarpılınca polinomun kendisi çıkıyor.")
        except ValueError as e:
            st.error(f"Giriş okunamadı: {e}")


# =============================================================================
# 6. GAUSS-JORDAN VE ÖZVEKTÖRLER
# =============================================================================

def gauss_jordan():
    fikir("""
    Her özdeğer λ için **(λI − A)X = 0** sistemini tahtadaki gibi satır işlemleriyle çözeriz. Her sütunda:
    **pivot seç** (önce 1 ya da −1 olanı) → **pivotu 1 yap** → **sütundaki diğer elemanları sıfırla**.
    Pivotu olmayan sütunlar **serbest değişkendir**: her birine sırayla 1 (diğerlerine 0) verip özvektörleri okuruz.
    Aynı fonksiyon rank ve ters matris için de kullanılıyor.
    """)
    formuller(r"R_i \to R_i - f\,R_p \quad(\text{pivot sütununu sıfırla}),\qquad "
              r"x_{\text{pivot}} = -\sum_{s\,\in\,\text{serbest}} R_{i s}\, x_s",
              r"\text{Ters matris: } [\,A \mid I\,] \;\xrightarrow{\text{Gauss-Jordan}}\; [\,I \mid A^{-1}\,]")
    c1, c2 = st.columns([1.15, 1])
    with c1:
        st.markdown("#### 💻 Kod")
        kod(satir_indirge, "Gauss-Jordan (her adımı kaydederek)")
        satir_satir(
            "`r`: sıradaki pivot satırı. Her sütun `c` için o sütunda sıfırdan farklı eleman aranır; yoksa serbest değişken.",
            "**a)** Pivot seçimi: önce 1, yoksa −1, yoksa ilk sıfırdan farklı eleman (tahtadaki gibi kolay hesap için).",
            "**b)** Gerekirse satır değiştirilir: Rᵣ ↔ Rₚ.",
            "**c)** Pivot 1 değilse satır pivota bölünür (kesirle tam bölme).",
            "**d)** Diğer her satırdan, pivot satırının f katı çıkarılır → sütunda tek 1 kalır.",
            "Her adımda yapılan işlemler yazı olarak saklanır; ekrandaki kırmızı satır işlemleri buradan gelir.")
        kod(sifir_uzayi, "Serbest değişkenlerden özvektörler")
        kod(ozvektorler, "Hepsi bir arada: λ'nın özvektörleri")
        with st.expander("Ters matris kodu (aynı Gauss-Jordan)"):
            kod(ters)
        soyle("Özvektör bulmak için ayrı bir yöntem yazmadık; özvektörler (λI − A)X = 0 sisteminin çözümleri, "
              "o yüzden Gauss-Jordan yetiyor.")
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
    with st.expander("🧪 Ters matrisi dene"):
        try:
            B = matris_kutusu("Matris", "2 1\n5 3", "alg_g_ters")
            Bi = ters(B) if B.kare_mi() else None
            if Bi is None:
                st.warning("Tersi yok (det = 0) ya da kare değil.")
            else:
                formul("A^{-1} = " + L(Bi))
                sagla(B * Bi == Matris.birim(B.satir_sayisi), "$A\\cdot A^{-1} = I$")
        except ValueError as e:
            st.error(f"Giriş okunamadı: {e}")
    with st.expander("🧪 Bir vektör özvektör mü?"):
        ozvektor_mu_dene()


# =============================================================================
# 7. GRAM-SCHMIDT VE KAREKÖKLER
# =============================================================================

def gram_schmidt():
    fikir("""
    Simetrik matriste farklı özdeğerlerin özvektörleri zaten diktir, ama **aynı** özdeğerin özvektörleri dik
    olmayabilir. Gram-Schmidt her vektörden, önceki vektörler yönündeki parçasını (**izdüşümünü**) çıkarır;
    geriye dik bir vektör kalır. Sonra her vektör uzunluğuna bölünür (birim vektör). Uzunluk genelde √5, 3√2
    gibi çıkar; bunu ondalığa çevirmeden **c·√m** olarak tutuyoruz (`Kok` sınıfı), böylece QᵀQ = I tam sağlanıyor.
    """)
    formuller(r"Q_k = P_k - \sum_{j<k} \frac{\langle P_k, Q_j\rangle}{\langle Q_j, Q_j\rangle}\,Q_j,\qquad "
              r"\|v\| = \sqrt{\langle v, v\rangle},\qquad u = \frac{v}{\|v\|}",
              r"\sqrt{\tfrac{a}{b}} = \frac{\sqrt{ab}}{b},\qquad \sqrt{12} = \sqrt{4\cdot 3} = 2\sqrt{3}")
    c1, c2 = st.columns([1.15, 1])
    with c1:
        st.markdown("#### 💻 Kod")
        kod(gs_adimi, "Gram-Schmidt'in bir adımı")
        satir_satir(
            "Başta sonuç = v (Pₖ).",
            "Önceki her Qⱼ için oran = ⟨v, Qⱼ⟩ / ⟨Qⱼ, Qⱼ⟩ (izdüşüm katsayısı).",
            "v'den o yöndeki parça (Qⱼ · oran) çıkarılır.",
            "Kalan vektör öncekilerin hepsine diktir.")
        kod(karekok_ayir, "√q = c·√m biçimine getirme")
        satir_satir(
            "√(a/b) = √(a·b) / b: paydayı kökten kurtar.",
            "2², 3², 4², ... ile bölünebildiği sürece böl, kökün dışına çıkar.",
            "Sonuç (c, m): √q = c·√m, m'nin içinde kare çarpan kalmaz.")
        with st.expander("Kök sayılarla çarpma kodu (Kok sınıfı)"):
            kod(Kok.__mul__)
        soyle("Q'nun bir sütunundaki bütün elemanlar aynı √m'yi taşıyor; bu yüzden QᵀQ ve QᵀAQ çarpımlarında "
              "sadece aynı köklü terimler toplanıyor ve sonuç tam çıkıyor.")
    with c2:
        dene_basligi("Bir sayının karekökünü sadeleştir:")
        try:
            q = sayi_oku(st.text_input("q (≥ 0)", "12", key="alg_k_q"))
            if q < 0:
                raise ValueError("negatif sayı")
            c, m = karekok_ayir(q)
            formul(f"\\sqrt{{{L(q)}}} = " + (L(c) if m == 1 else L(Kok(c, m))))
        except ValueError as e:
            st.error(f"Giriş okunamadı: {e}")
    st.markdown("#### 🧪 Vektörlerle Gram-Schmidt dene")
    vektor_dene()
    with st.expander("📜 Teorem 6.2.1: simetrik matriste özvektörler neden dik? (ispat ve sayısal kontrol)"):
        teorem_dene()


# =============================================================================
# 8. ANA ALGORİTMA
# =============================================================================

def ana_algoritma():
    fikir("""
    Bütün parçaları birleştiren fonksiyon aşağıda: **25 satır**. Ders sayfasındaki adım adım çözüm
    (`kosegenlestir`) aynı adımları her ayrıntıyı tahtaya yazarak yapar; algoritmanın **özü** bu sade hâli.
    Simetrik matriste ek olarak Gram-Schmidt + birim yapma ile Q bulunur (7. sekme), Q⁻¹ = Qᵀ olur.
    """)
    formuller(r"\textbf{1) } \det(\lambda I - A)\;\to\;\textbf{2) } \lambda_i\;\to\;\textbf{3) } (\lambda_i I - A)X = 0"
              r"\;\to\;\textbf{4) } \text{geometrik} = \text{cebirsel?}\;\to\;\textbf{5) } P^{-1}AP = D")
    c1, c2 = st.columns([1.15, 1])
    with c1:
        st.markdown("#### 💻 Kod")
        kod(kosegenlestir_sade, "Köşegenleştirmenin sade hâli")
        satir_satir(
            "**Adım 1:** karakteristik polinom (4. sekme).",
            "**Adım 2:** rasyonel kök teoremiyle kökler (5. sekme); kökler n tane değilse dur.",
            "**Adım 3:** her özdeğer için Gauss-Jordan ile özvektörler (6. sekme).",
            "**Adım 4:** bir özdeğerin özvektör sayısı, kökün kaç kez çıktığından azsa **köşegenleşmez**.",
            "**Adım 5:** özvektörler yan yana → P, özdeğerler köşegene → D.",
            "**Sağlama:** P⁻¹AP gerçekten D mi? Tutmazsa hata verir.")
        soyle("Her adım önceki sekmelerdeki bir fonksiyon. Ana algoritma sadece onları doğru sırayla çağırıyor.")
    with c2:
        dene_basligi("Hızlı sonuç (ekrana adım yazmadan):")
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
                formul("P^{-1} = " + L(ters(P)))
                sagla(ters(P) * A * P == D, "$P^{-1}AP = D$")
        except ValueError as e:
            st.error(f"Giriş okunamadı: {e}")
    st.markdown("#### 🧪 Adım adım tam çözüm (tüm sağlamalarla)")
    kendi_matris_dene()


# =============================================================================
# 9. UYGULAMALAR
# =============================================================================

def uygulamalar():
    fikir("""
    Köşegenleştirmenin faydası: D köşegen olduğu için Dᵏ ve e^(Dt) sadece köşegen elemanlarla hesaplanır.
    **Aᵏ = PDᵏP⁻¹** ve **X' = AX** sistemi X = PY dönüşümüyle birbirinden ayrı denklemlere iner: yᵢ = cᵢe^(λᵢt).
    Bu ifadeleri tutmak için `UstelToplam` sınıfı var: bir sözlük, anahtar (λ, sabit no), değer katsayı.
    Türev almak = her katsayıyı λ ile çarpmak.
    """)
    formuller(r"A^k = P\,D^k\,P^{-1},\qquad D^k = \mathrm{diag}(\lambda_1^k, \dots, \lambda_n^k)",
              r"\frac{d}{dt}\,c\,e^{\lambda t} = \lambda\,c\,e^{\lambda t},\qquad X = PY,\;\; y_i = c_i e^{\lambda_i t}")
    c1, c2 = st.columns([1.15, 1])
    with c1:
        st.markdown("#### 💻 Kod")
        kod(UstelToplam.turev, "Türev")
        kod(UstelToplam.k_icin, "Aᵏ formülünde k yerine sayı koymak")
        satir_satir(
            "`self.t` sözlüğü: {(λ, j): katsayı} → katsayı · cⱼ · e^(λt) terimlerinin toplamı.",
            "Türevde her terimin katsayısı λ ile çarpılır, anahtarlar aynı kalır.",
            "Aᵏ yorumunda aynı sözlük Σ katsayı · λᵏ demek; k_icin bunu bir k sayısı için hesaplar.")
        soyle("Sembolik hesap kütüphanesi olmadan e^(λt)'li ifadeleri bu küçük sözlükle tutuyoruz; "
              "X' − AX = 0 sağlaması da bu türev kuralıyla yapılıyor.")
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
    ("1 · Kesirler", kesirler),
    ("2 · Polinom", polinomlar),
    ("3 · Determinant", determinant),
    ("4 · Karakteristik polinom", karakteristik),
    ("5 · Özdeğerler", ozdegerler),
    ("6 · Gauss-Jordan ve özvektör", gauss_jordan),
    ("7 · Gram-Schmidt ve √", gram_schmidt),
    ("8 · Ana algoritma", ana_algoritma),
    ("9 · Uygulamalar", uygulamalar),
]


def goster():
    sayfa_basligi("Algoritma ve kod",
                  "Kütüphanesiz: her adımın fikri, formülü, gerçek kodu ve deneme kutusu. Soldan sağa sırayla anlat.")
    for sekme, (_, fonk) in zip(st.tabs([ad for ad, _ in SEKMELER]), SEKMELER):
        with sekme:
            fonk()
