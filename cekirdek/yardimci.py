"""Ortak yardımcılar: semboller, LaTeX yazdırma, sadeleştirme, sağlama kutuları,
iç çarpım / norm / tam sayılı vektör."""

from functools import reduce

import sympy as sp

from cekirdek.sunum import baslik, formul, sagla, yaz

# Ekran fonksiyonları sunum.py'de; eski importlar çalışsın diye buradan da verilir.
DISA_AKTARILAN = (baslik, formul, sagla, yaz)

lam = sp.Symbol("lambda")
t = sp.Symbol("t", real=True)
k = sp.Symbol("k", integer=True, nonnegative=True)


def L(x):
    """Sympy nesnesini LaTeX'e çevirir. Tek başına kesirler büyük (dfrac),
    matris içindekiler normal boy (satırlar üst üste binmesin)."""
    if isinstance(x, sp.MatrixBase):
        return sp.latex(x)
    return sp.latex(x).replace(r"\frac", r"\dfrac")


def birim_eleman(a, nr):
    """a / ‖Q‖ değerini kitaptaki gibi yazar: -1/√5, 2/(3√5) ..."""
    a, nr = sp.sympify(a), sp.sympify(nr)
    if a == 0:
        return "0"
    if nr.is_rational or not a.is_rational:
        return sp.latex(sade(a / nr))
    c, kok = nr.as_coeff_Mul()  # nr = c * sqrt(m)
    oran = sp.Rational(a) / c
    pay, payda = sp.fraction(oran)
    isaret = "-" if pay < 0 else ""
    payda_yazi = (sp.latex(payda) if payda != 1 else "") + sp.latex(kok)
    return f"{isaret}\\frac{{{abs(pay)}}}{{{payda_yazi}}}"


def birim_matris_yazi(Q, normlar):
    """Sütunları Q_i/‖Q_i‖ olan matrisi kitap biçiminde LaTeX olarak yazar."""
    n = Q[0].rows
    satirlar = [" & ".join(birim_eleman(Q[j][i], normlar[j]) for j in range(len(Q))) for i in range(n)]
    return r"\begin{bmatrix}" + r" \\ ".join(satirlar) + r"\end{bmatrix}"


def sade(x):
    """Bir ifadeyi sadeleştirir (kökleri paydadan kurtarır)."""
    return sp.radsimp(sp.simplify(x))


def sadeM(M):
    return sp.Matrix(M).applyfunc(sade)


def sifir_mi(M):
    """Matrisin tüm elemanları 0 mı?"""
    return all(sade(sp.expand(x)) == 0 for x in sp.Matrix(M))


def par(x):
    """Negatif ya da toplam ise parantez içine alır: (-2), (λ-4)."""
    x = sp.sympify(x)
    s = L(x)
    if x.is_Add or x.could_extract_minus_sign():
        return r"\left(" + s + r"\right)"
    return s


def vmat(M):
    """Determinant çizgileriyle matris: |a b; c d|"""
    satirlar = [" & ".join(L(M[i, j]) for j in range(M.cols)) for i in range(M.rows)]
    return r"\begin{vmatrix}" + r" \\ ".join(satirlar) + r"\end{vmatrix}"


def ic_carpim(u, v):
    """<u, v> değerini ve açık yazılışını döndürür."""
    yazi = " + ".join(f"{par(a)}\\cdot {par(b)}" for a, b in zip(u, v))
    return sade(sp.Matrix(u).dot(sp.Matrix(v))), yazi


def norm(v):
    """‖v‖ değerini ve kök içini döndürür."""
    ic = " + ".join(f"{par(a)}^2" for a in v)
    return sade(sp.sqrt(sp.Matrix(v).dot(sp.Matrix(v)))), ic


def tam_sayili(v):
    """Kesirli vektörü tam sayılı hâle getirir. (Özvektörün katı yine özvektördür.)"""
    v = sp.Matrix(v)
    if all(x.is_rational for x in v) and any(x != 0 for x in v):
        payda = reduce(sp.ilcm, [sp.fraction(x)[1] for x in v], 1)
        w = v * payda
        bolen = reduce(sp.igcd, [int(x) for x in w if x != 0], 0)
        w = w / bolen
        return w, sp.Rational(payda, bolen)
    return v, sp.Integer(1)


def kose(liste):
    return sp.diag(*liste)
