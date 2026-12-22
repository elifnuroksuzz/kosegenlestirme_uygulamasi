"""LATEX YAZDIRMA: hesaplanan nesneleri ekranda matematik yazısıyla gösterir.

Sayılar, polinomlar, kökler, matrisler ve üstel toplamlar LaTeX metnine çevrilir.
Hesapla ilgisi yoktur; sadece görünüm. (Hesaplar sayilar.py, polinom.py, matris.py, ustel.py'de.)

İçindekiler:
  1. Sayı ve kök yazımı      → 3,  -\\dfrac{1}{2},  2\\sqrt{3}
  2. Polinom yazımı          → \\lambda^{3} - 5 \\lambda^{2} + 7 \\lambda - 3
  3. Matris yazımı           → \\begin{bmatrix} ... \\end{bmatrix},  |...| (determinant)
  4. Üstel toplam yazımı     → 2 c_{1} e^{2t} - e^{-t}
  5. Ortak giriş noktası L(x) ve parantez kuralı par(x)
"""

from fractions import Fraction

from cekirdek.matris import Matris
from cekirdek.polinom import Polinom
from cekirdek.sayilar import Kok
from cekirdek.ustel import UstelToplam


# =============================================================================
# 1. SAYI VE KÖK
# =============================================================================

def sayi_yazi(x, buyuk=True):
    """Kesir: tek başına büyük (\\dfrac), matris içinde normal boy (\\frac)."""
    x = Fraction(x)
    if x.denominator == 1:
        return str(x.numerator)
    kesir = r"\dfrac" if buyuk else r"\frac"
    isaret = "-" if x < 0 else ""
    return f"{isaret}{kesir}{{{abs(x.numerator)}}}{{{x.denominator}}}"


def kok_yazi(x, buyuk=True):
    """c·√m:  2\\sqrt{3},  -\\sqrt{2},  \\frac{\\sqrt{6}}{3}"""
    c, m = x.c, x.m
    isaret = "-" if c < 0 else ""
    c = abs(c)
    kok = rf"\sqrt{{{m}}}"
    if c.denominator == 1:
        return isaret + ("" if c == 1 else str(c.numerator)) + kok
    kesir = r"\dfrac" if buyuk else r"\frac"
    pay = ("" if c.numerator == 1 else str(c.numerator)) + kok
    return f"{isaret}{kesir}{{{pay}}}{{{c.denominator}}}"


def katsayi_yazi(c):
    """Bir harfin önündeki katsayı: 1 → '', -1 → '-', 3 → '3', 1/2 → '\\frac{1}{2}'"""
    if c == 1:
        return ""
    if c == -1:
        return "-"
    return sayi_yazi(c, buyuk=False)


# =============================================================================
# 2. POLİNOM
# =============================================================================

def terimleri_birlestir(terimler):
    """['2x', '-3y', 'z'] → '2x - 3y + z'"""
    yazi = ""
    for t in terimler:
        if not yazi:
            yazi = t
        elif t.startswith("-"):
            yazi += " - " + t[1:]
        else:
            yazi += " + " + t
    return yazi or "0"


def polinom_yazi(p, harf=r"\lambda"):
    terimler = []
    for us in range(len(p.k) - 1, -1, -1):          # en büyük dereceden başla
        c = p.k[us]
        if c == 0:
            continue
        if us == 0:
            terimler.append(sayi_yazi(c, buyuk=False))
            continue
        guc = harf if us == 1 else f"{harf}^{{{us}}}"
        k = katsayi_yazi(c)
        terimler.append(f"{k} {guc}".strip() if k not in ("", "-") else k + guc)
    return terimleri_birlestir(terimler)


def carpanli_yazi(kokler, kalan=None, harf=r"\lambda"):
    """Kökleri bilinen polinomu çarpanlarıyla yazar: (λ - 1)^{2} (λ + 2)"""
    parcalar = []
    for r in sorted(kokler):
        m = kokler[r]
        if r == 0:
            parca = harf
        else:
            parca = r"\left(" + polinom_yazi(Polinom([-r, 1]), harf) + r"\right)"
        parcalar.append(parca + (f"^{{{m}}}" if m > 1 else ""))
    if kalan is not None and not kalan.sabit_mi():
        parcalar.append(r"\left(" + polinom_yazi(kalan, harf) + r"\right)")
    elif kalan is not None and kalan.k[0] != 1:
        parcalar.insert(0, katsayi_yazi(kalan.k[0]))
    return " ".join(parcalar)


def ikinci_derece_kok_yazi(gercek, sanal, c, m, isaret):
    """a ± c√m  (sanal ise a ± c√m·i) kökünü yazar. Örnek: \\frac{1}{2} + \\frac{\\sqrt{33}}{2}"""
    kok = kok_yazi(Kok(c, m), buyuk=False) if m != 1 else sayi_yazi(c, buyuk=False)
    if kok == "1" and sanal:
        kok = ""
    ikinci = kok + (" i" if sanal else "")
    if gercek == 0:
        return ("-" if isaret < 0 else "") + ikinci.strip()
    return sayi_yazi(gercek, buyuk=False) + (" + " if isaret > 0 else " - ") + ikinci.strip()


# =============================================================================
# 3. MATRİS
# =============================================================================

def matris_yazi(M, ortam="bmatrix"):
    satirlar = [" & ".join(L(x, buyuk=False) for x in satir) for satir in M.v]
    return rf"\begin{{{ortam}}}" + r" \\ ".join(satirlar) + rf"\end{{{ortam}}}"


def vmat(M):
    """Determinant çizgileriyle matris: |a b; c d|"""
    return matris_yazi(M, "vmatrix")


# =============================================================================
# 4. ÜSTEL TOPLAM
# =============================================================================

def ustel_yazi(lam, harf="t"):
    """e^{λt}:  λ=0 → '' (e⁰ = 1),  λ=1 → e^{t},  λ=-1 → e^{-t},  λ=2 → e^{2t}"""
    if lam == 0:
        return ""
    return f"e^{{{katsayi_yazi(lam)}{harf}}}"


def kuvvet_yazi(lam, harf="k"):
    """λᵏ:  1 → '' ,  2 → 2^{k},  -1 → (-1)^{k},  1/2 → (\\frac{1}{2})^{k}"""
    if lam == 1:
        return ""
    if lam < 0 or Fraction(lam).denominator != 1:
        return rf"\left({sayi_yazi(lam, buyuk=False)}\right)^{{{harf}}}"
    return f"{sayi_yazi(lam)}^{{{harf}}}"


def ustel_toplam_yazi(u, tur="ustel"):
    """tur = 'ustel' → c·e^{λt},  tur = 'kuvvet' → c·λ^{k}"""
    terimler = []
    for (lam, j), c in u.sirali_terimler():
        parcalar = []
        if j is not None:
            parcalar.append(f"c_{{{j + 1}}}")
        e = ustel_yazi(lam) if tur == "ustel" else kuvvet_yazi(lam)
        if e:
            parcalar.append(e)
        harfler = " ".join(parcalar)
        if not harfler:
            terimler.append(sayi_yazi(c, buyuk=False))
        else:
            k = katsayi_yazi(c)
            terimler.append(f"{k} {harfler}".strip() if k not in ("", "-") else k + harfler)
    return terimleri_birlestir(terimler)


def dogrusal_yazi(katsayilar, isimler):
    """Σ katsayı·isim:  [-3, 1], ['x_3', 'x_2'] → '-3 x_3 + x_2'"""
    terimler = []
    for c, ad in zip(katsayilar, isimler):
        if c == 0:
            continue
        k = katsayi_yazi(c)
        terimler.append(f"{k} {ad}".strip() if k not in ("", "-") else k + ad)
    return terimleri_birlestir(terimler)


# =============================================================================
# 5. ORTAK GİRİŞ NOKTASI
# =============================================================================

def L(x, buyuk=True):
    """Her türü LaTeX'e çevirir."""
    if isinstance(x, Matris):
        return matris_yazi(x)
    if isinstance(x, Polinom):
        return polinom_yazi(x)
    if isinstance(x, Kok):
        return kok_yazi(x, buyuk)
    if isinstance(x, UstelToplam):
        return ustel_toplam_yazi(x)
    if isinstance(x, (int, Fraction)):
        return sayi_yazi(x, buyuk)
    return str(x)


def par(x):
    """Negatif ya da birden çok terimli ise parantez içine alır: (-2), (λ - 4)."""
    s = L(x)
    if isinstance(x, Polinom):
        gerek = sum(1 for a in x.k if a != 0) > 1 or x.bas_katsayi() < 0
    elif isinstance(x, UstelToplam):
        gerek = len(x.t) > 1 or s.startswith("-")
    else:
        gerek = s.startswith("-") or (" + " in s) or (" - " in s)
    return r"\left(" + s + r"\right)" if gerek else s
