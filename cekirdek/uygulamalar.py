"""KÖŞEGENLEŞTİRMENİN UYGULAMALARI.

  1. X' = AX homojen sistemi   →  X = PY,  Y' = DY,  yᵢ = cᵢe^(λᵢt)
  2. Aᵏ formülü                →  Aᵏ = P Dᵏ P⁻¹
  3. Cayley-Hamilton ile A⁻¹   →  Δ(A) = 0'dan A⁻¹'i çekmek
  4. Kuadrik yüzeyin türü       →  özdeğerlerin işaretleri

Elemanları e^(λt) ya da λᵏ içeren matrisler UstelToplam sınıfıyla tutulur (ustel.py).
"""

from cekirdek.kosegenlestirme import carpanlari, karakteristik_polinom, t_sifirda, ustel_matris
from cekirdek.latex import carpanli_yazi, kuvvet_yazi, polinom_yazi, ustel_toplam_yazi, ustel_yazi
from cekirdek.matris import Matris
from cekirdek.sunum import uyari
from cekirdek.ustel import UstelToplam
from cekirdek.yardimci import L, baslik, formul, kose, sagla, yaz


# =============================================================================
# 1. HOMOJEN SİSTEM  X' = AX
# =============================================================================

def ode_goster(A, r, X0=None):
    """X' = AX homojen sistemini köşegenleştirme ile çözer."""
    n = A.satir_sayisi
    P, Pi, ozd = r["Pint"], r["Pint_inv"], r["ozd"]
    baslik("Homojen sistemin çözümü: X' = AX")
    yaz("Değişken değiştirme $X = PY$ yapılır ($P$ sabit matris):")
    formul(r"X' = AX \;\Rightarrow\; PY' = APY \;\Rightarrow\; Y' = P^{-1}AP\,Y = DY")
    yaz("D köşegen olduğu için denklemler **birbirinden ayrılır** (her biri tek değişkenli):")
    formul(r",\quad ".join(f"y_{i+1}' = {L(l)}\\,y_{i+1}" for i, l in enumerate(ozd))
           + r"\;\;\Rightarrow\;\; "
           + r",\quad ".join(f"y_{i+1} = c_{i+1}{ustel_yazi(l)}" for i, l in enumerate(ozd)))

    # Y = (c₁e^(λ₁t), ..., cₙe^(λₙt)),  X = PY
    Y = Matris.vektor([UstelToplam.terim(l, 1, j) for j, l in enumerate(ozd)])
    X = P * Y
    formul("X = PY = " + " + ".join(f"c_{i+1}{ustel_yazi(l)}{L(P.sutun(i))}" for i, l in enumerate(ozd)))
    formul("X(t) = " + L(Matris.vektor([f"x_{{{i+1}}}" for i in range(n)])) + " = " + L(X))
    # Sağlama: türev kuralı d/dt[c·e^(λt)] = λ·c·e^(λt) ile X' - AX = 0 mı?
    sagla((X.uygula(lambda x: x.turev()) - A * X).tum_sifir_mi(),
          "Çözüm sisteme konunca $X' - AX = 0$ çıkıyor (türev: $\\frac{d}{dt}e^{\\lambda t} = \\lambda e^{\\lambda t}$).")

    if X0 is None:
        return X, None

    # Başlangıç koşulu: X(0) = PC  →  C = P⁻¹X(0)
    baslik("Başlangıç koşulu")
    yaz(f"$X(0) = {L(X0)}$ ise $t = 0$'da $X(0) = PC$, yani $C = P^{{-1}}X(0)$:")
    C = Pi * X0
    formul("C = P^{-1}X(0) = " + L(Pi) + L(X0) + " = " + L(C))
    degerler = {j: C[j] for j in range(n)}
    Xp = X.uygula(lambda x: x.sabitleri_koy(degerler))
    formul("X(t) = " + L(Xp))
    sagla(Xp.uygula(t_sifirda) == X0, "$X(0)$ verilen başlangıç değerine eşit.")
    sagla(ustel_matris(r) * X0 == Xp, "Aynı sonuç $X(t) = e^{At}X(0)$ formülüyle de elde ediliyor.")
    return X, Xp


# =============================================================================
# 2. Aᵏ = P Dᵏ P⁻¹
# =============================================================================

def kuvvet_matrisi_yazi(M):
    """Elemanları λᵏ toplamı olan matrisi yazar."""
    return L(M.uygula(lambda x: ustel_toplam_yazi(x, "kuvvet") if isinstance(x, UstelToplam) else L(x, buyuk=False)))


def k_icin(M, k):
    """Aᵏ formülünde k yerine sayı koyar."""
    return M.uygula(lambda x: x.k_icin(k) if isinstance(x, UstelToplam) else x)


def kuvvet_goster(A, r, ornek_k=5):
    baslik("Aᵏ hesabı")
    P, Pi, ozd = r["Pint"], r["Pint_inv"], r["ozd"]
    yaz("$A = PDP^{-1}$ ise $A^k = (PDP^{-1})(PDP^{-1})\\cdots = PD^kP^{-1}$ (aradaki $P^{-1}P = I$'ler düşer). "
        "Köşegen matrisin kuvveti: köşegen elemanların kuvveti.")
    Dk = kose([UstelToplam.terim(l) for l in ozd])           # diag(λ₁ᵏ, ..., λₙᵏ)
    Ak = P * Dk * Pi
    formul("A^k = PD^kP^{-1} = " + L(P) + kuvvet_matrisi_yazi(Dk) + L(Pi))
    formul("A^k = " + kuvvet_matrisi_yazi(Ak))
    sagla(k_icin(Ak, 1) == A, "$k = 1$ için formül A'yı veriyor.")
    A5 = k_icin(Ak, ornek_k)
    formul(f"A^{{{ornek_k}}} = " + L(A5))
    sagla(A5 == A ** ornek_k, f"$A^{{{ornek_k}}}$ doğrudan çarpımla ($A\\cdot A\\cdots A$) aynı çıkıyor.")


# =============================================================================
# 3. CAYLEY-HAMILTON:  Δ(A) = Aⁿ + aₙ₋₁Aⁿ⁻¹ + ... + a₀I = 0
#    a₀ ≠ 0 ise  A(Aⁿ⁻¹ + ... + a₁I) = -a₀I  →  A⁻¹ = -(1/a₀)(Aⁿ⁻¹ + ... + a₁I)
# =============================================================================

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
    n = A.satir_sayisi
    baslik("Cayley-Hamilton ile ters matris")
    p = karakteristik_polinom(A)
    a = list(reversed(p.k))                          # [1, aₙ₋₁, ..., a₀]
    kokler, kalan = carpanlari(p)
    formul(r"\Delta_A(\lambda) = " + polinom_yazi(p) + " = " + carpanli_yazi(kokler, kalan))
    yaz("**Teorem (Cayley-Hamilton):** Her kare matris kendi karakteristik denklemini sağlar: $\\Delta_A(A) = 0$.")
    kuvvetler = [A ** i for i in range(n + 1)]
    pA = Matris.sifir(n)
    for i, c in enumerate(a):
        pA = pA + kuvvetler[n - i] * c
    formul(r"\Delta_A(A) = " + _polinom_terimleri(a, n) + " = " + L(pA))
    sagla(pA.tum_sifir_mi(), "$\\Delta_A(A)$ gerçekten sıfır matris.")
    a0 = a[-1]
    formul(f"\\det A = (-1)^{{{n}}}\\Delta_A(0) = {L((-1) ** n * a0)}")
    if a0 == 0:
        uyari("Sabit terim 0 → $\\det A = 0$ → A tersinir değil, bu yolla ters alınamaz.")
        return
    yaz("Sabit terimi karşıya atıp A parantezine alalım:")
    B = Matris.sifir(n)
    for i, c in enumerate(a[:-1]):
        B = B + kuvvetler[n - 1 - i] * c
    formul(f"A\\left({_polinom_terimleri(a[:-1], n - 1)}\\right) = {L(-a0)}\\,I"
           f"\\quad\\Rightarrow\\quad A^{{-1}} = \\frac{{1}}{{{L(-a0)}}}\\left({_polinom_terimleri(a[:-1], n - 1)}\\right)")
    if n >= 3:
        formul("A^2 = " + L(A ** 2))
    formul(_polinom_terimleri(a[:-1], n - 1) + " = " + L(B))
    Ainv = B / (-a0)
    formul("A^{-1} = " + L(Ainv))
    sagla(A * Ainv == Matris.birim(n), "$A\\cdot A^{-1} = I$.")


# =============================================================================
# 4. KUADRİK YÜZEY TÜRÜ (λ₁y₁² + λ₂y₂² + λ₃y₃² = sağ taraf)
# =============================================================================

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
