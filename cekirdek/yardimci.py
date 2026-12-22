"""ORTAK YARDIMCILAR: diğer dosyaların sık kullandığı küçük fonksiyonlar.

İçindekiler:
  1. λ polinomu, köşegen matris kısayolu
  2. İç çarpım ve norm (açık yazılışlarıyla birlikte)
  3. Kesirli vektörü tam sayılı yapma (özvektörün katı yine özvektördür)
  4. Birim vektörlü Q matrisini kitaptaki gibi yazma (-1/√2, 1/√6 ...)
"""

from fractions import Fraction

from cekirdek.latex import L, par, vmat, sayi_yazi                # noqa: F401  (diğer dosyalar buradan alır)
from cekirdek.matris import Matris, ic_carpim_degeri
from cekirdek.polinom import Polinom
from cekirdek.sayilar import Kok, ebob_listesi, ekok_listesi, karekok
from cekirdek.sunum import baslik, formul, sagla, yaz              # noqa: F401

# =============================================================================
# 1. KISAYOLLAR
# =============================================================================

lam = Polinom.lam()          # λ


def kose(liste):
    """D = diag(λ₁, λ₂, ...)"""
    return Matris.kosegen(liste)


# =============================================================================
# 2. İÇ ÇARPIM VE NORM
# =============================================================================

def ic_carpim(u, v):
    """<u, v> değerini ve açık yazılışını döndürür: (değer, '1·2 + (-1)·0 + ...')"""
    yazi = " + ".join(f"{par(a)}\\cdot {par(b)}" for a, b in zip(u, v))
    return ic_carpim_degeri(u, v), yazi


# Ne işe yarar: Vektörün uzunluğu: ‖v‖ = √<v, v>.
def norm(v):
    """‖v‖ = √<v, v>. Değer (Fraction ya da Kok) ve kök içinin yazılışı döner."""
    ic = " + ".join(f"{par(a)}^2" for a in v)
    return karekok(ic_carpim_degeri(v, v)), ic


# =============================================================================
# 3. TAM SAYILI VEKTÖR
#    v = (1/2, -1, 3/4) → paydaların ekoku 4 ile çarp → (2, -4, 3)
#    Sonra payların ebobuna böl (ortak çarpan varsa küçült).
# =============================================================================

# Ne işe yarar: Kesirli vektörü tam sayılı yapar (özvektörün katı yine özvektördür).
def tam_sayili(v):
    """Dönüş: (tam sayılı vektör, çarpılan sayı)."""
    if all(x == 0 for x in v):
        return v, 1
    payda = ekok_listesi(x.denominator for x in v)
    w = v * payda
    bolen = ebob_listesi(x.numerator for x in w if x != 0)
    return w / bolen, Fraction(payda, bolen)


# =============================================================================
# 4. BİRİM VEKTÖRLERİ KİTAPTAKİ GİBİ YAZMA
#    a / ‖Q‖ ifadesi ‖Q‖ = c√m ise a/(c√m) olarak yazılır: -1/√2, 2/(3√5) ...
# =============================================================================

def birim_eleman(a, nr):
    if a == 0:
        return "0"
    if not isinstance(nr, Kok):                        # norm tam sayı/kesir çıktıysa düz böl
        return sayi_yazi(a / nr, buyuk=False)
    oran = a / nr.c
    pay, payda = abs(oran.numerator), oran.denominator
    isaret = "-" if oran < 0 else ""
    payda_yazi = (str(payda) if payda != 1 else "") + rf"\sqrt{{{nr.m}}}"
    return f"{isaret}\\frac{{{pay}}}{{{payda_yazi}}}"


def birim_matris_yazi(Q, normlar):
    """Sütunları Qᵢ/‖Qᵢ‖ olan matrisi LaTeX olarak yazar."""
    n = Q[0].satir_sayisi
    satirlar = [" & ".join(birim_eleman(Q[j][i], normlar[j]) for j in range(len(Q))) for i in range(n)]
    return r"\begin{bmatrix}" + r" \\ ".join(satirlar) + r"\end{bmatrix}"
