"""Köşegenleştirmenin uygulamaları: X' = AX homojen sistem, Aᵏ, Cayley-Hamilton ile A⁻¹,
kuadrik yüzey türü."""

import sympy as sp

from cekirdek.sunum import uyari
from cekirdek.yardimci import L, baslik, formul, k, kose, lam, sadeM, sagla, sifir_mi, t, yaz

def ode_goster(A, r, X0=None):
    """X' = AX homojen sistemini köşegenleştirme ile çözer."""
    n = A.rows
    P, Pi, ozd = r["Pint"], r["Pint_inv"], r["ozd"]
    cs = sp.symbols(f"c1:{n+1}")
    baslik("Homojen sistemin çözümü: X' = AX")
    yaz("Değişken değiştirme $X = PY$ yapılır ($P$ sabit matris):")
    formul(r"X' = AX \;\Rightarrow\; PY' = APY \;\Rightarrow\; Y' = P^{-1}AP\,Y = DY")
    yaz("D köşegen olduğu için denklemler **birbirinden ayrılır** (her biri tek değişkenli):")
    formul(r",\quad ".join(f"y_{i+1}' = {L(l)}\\,y_{i+1}" for i, l in enumerate(ozd))
           + r"\;\;\Rightarrow\;\; "
           + r",\quad ".join(f"y_{i+1} = c_{i+1}e^{{{L(l * t)}}}" for i, l in enumerate(ozd)))
    Y = sp.Matrix([c * sp.exp(l * t) for c, l in zip(cs, ozd)])
    X = (P * Y).applyfunc(sp.expand)
    formul("X = PY = " + " + ".join(f"c_{i+1}e^{{{L(l * t)}}}{L(P[:, i])}" for i, l in enumerate(ozd)))
    formul("X(t) = " + L(sp.Matrix(sp.symbols(f"x1:{n+1}"))) + " = " + L(X))
    sagla(sifir_mi(X.diff(t) - A * X), "Çözüm sisteme konunca $X' - AX = 0$ çıkıyor (sembolik türev ile kontrol).")
    if X0 is not None:
        baslik("Başlangıç koşulu")
        yaz(f"$X(0) = {L(X0)}$ ise $t = 0$'da $X(0) = PC$, yani $C = P^{{-1}}X(0)$:")
        C = sadeM(Pi * X0)
        formul("C = P^{-1}X(0) = " + L(Pi) + L(X0) + " = " + L(C))
        Xp = X.subs(dict(zip(cs, C))).applyfunc(sp.expand)
        formul("X(t) = " + L(Xp))
        sagla(sifir_mi(Xp.subs(t, 0) - X0), "$X(0)$ verilen başlangıç değerine eşit.")
        eAt = (P * kose([sp.exp(l * t) for l in ozd]) * Pi).applyfunc(sp.expand)
        sagla(sifir_mi(eAt * X0 - Xp), "Aynı sonuç $X(t) = e^{At}X(0)$ formülüyle de elde ediliyor.")
        return X, Xp
    return X, None


def kuvvet_goster(A, r, ornek_k=5):
    baslik("Aᵏ hesabı")
    P, Pi, ozd = r["Pint"], r["Pint_inv"], r["ozd"]
    yaz("$A = PDP^{-1}$ ise $A^k = (PDP^{-1})(PDP^{-1})\\cdots = PD^kP^{-1}$ (aradaki $P^{-1}P = I$'ler düşer). "
        "Köşegen matrisin kuvveti: köşegen elemanların kuvveti.")
    Dk = kose([l ** k for l in ozd])
    Ak = (P * Dk * Pi).applyfunc(lambda x: sp.factor_terms(sp.expand(x)))
    formul("A^k = PD^kP^{-1} = " + L(P) + L(Dk) + L(Pi))
    formul("A^k = " + L(Ak))
    sagla(sifir_mi(Ak.subs(k, 1) - A), "$k = 1$ için formül A'yı veriyor.")
    A5 = Ak.subs(k, ornek_k).applyfunc(sp.simplify)
    formul(f"A^{{{ornek_k}}} = " + L(A5))
    sagla(A5 == A ** ornek_k, f"$A^{{{ornek_k}}}$ doğrudan çarpımla ($A\\cdot A\\cdots A$) aynı çıkıyor.")


def _polinom_terimleri(katsayilar, ust):
    """[c_ust, ..., c_0] katsayılarını 'A^3 - 5A^2 + 7A - 3I' gibi yazar."""
    terimler = []
    for i, c in enumerate(katsayilar):
        us = ust - i
        if c == 0:
            continue
        m = "I" if us == 0 else ("A" if us == 1 else f"A^{us}")
        isaret = "-" if c < 0 else ("+" if terimler else "")
        kat = "" if abs(c) == 1 else L(abs(c))
        terimler.append(f"{isaret} {kat}{m}")
    return " ".join(terimler)


def cayley_hamilton_goster(A):
    n = A.rows
    baslik("Cayley-Hamilton ile ters matris")
    p = sp.Poly(sp.expand((lam * sp.eye(n) - A).det()), lam)
    a = p.all_coeffs()  # [1, a_{n-1}, ..., a_0]
    formul(r"\Delta_A(\lambda) = " + L(p.as_expr()) + " = " + L(sp.factor(p.as_expr())))
    yaz("**Teorem (Cayley-Hamilton):** Her kare matris kendi karakteristik denklemini sağlar: $\\Delta_A(A) = 0$.")
    kuvvetler = [A ** i for i in range(n + 1)]
    pA = sum((c * kuvvetler[n - i] for i, c in enumerate(a)), sp.zeros(n))
    formul(r"\Delta_A(A) = " + _polinom_terimleri(a, n) + " = " + L(pA))
    sagla(pA == sp.zeros(n), "$\\Delta_A(A)$ gerçekten sıfır matris.")
    a0 = a[-1]
    formul(f"\\det A = (-1)^{{{n}}}\\Delta_A(0) = {L((-1) ** n * a0)}")
    if a0 == 0:
        uyari("Sabit terim 0 → $\\det A = 0$ → A tersinir değil, bu yolla ters alınamaz.")
        return
    yaz("Sabit terimi karşıya atıp A parantezine alalım:")
    B = sum((c * kuvvetler[n - 1 - i] for i, c in enumerate(a[:-1])), sp.zeros(n))
    formul(f"A\\left({_polinom_terimleri(a[:-1], n - 1)}\\right) = {L(-a0)}\\,I"
           f"\\quad\\Rightarrow\\quad A^{{-1}} = \\frac{{1}}{{{L(-a0)}}}\\left({_polinom_terimleri(a[:-1], n - 1)}\\right)")
    if n >= 3:
        formul("A^2 = " + L(A ** 2))
    formul(_polinom_terimleri(a[:-1], n - 1) + " = " + L(B))
    Ainv = sadeM(B / (-a0))
    formul("A^{-1} = " + L(Ainv))
    sagla(sadeM(A * Ainv) == sp.eye(n), "$A\\cdot A^{-1} = I$.")


def kuadrik_tur(ozd, sag):
    arti = sum(1 for l in ozd if l > 0)
    eksi = sum(1 for l in ozd if l < 0)
    sifir = len(ozd) - arti - eksi
    if len(ozd) == 3 and sag > 0:
        if arti == 3:
            return "elipsoid"
        if arti == 2 and eksi == 1:
            return "tek parçalı hiperboloid"
        if arti == 1 and eksi == 2:
            return "iki parçalı hiperboloid"
        if sifir == 1 and arti == 2:
            return "eliptik silindir"
        if sifir == 1 and arti == 1 and eksi == 1:
            return "hiperbolik silindir"
    return "standart forma bakarak tanımlanır"
