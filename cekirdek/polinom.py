"""POLİNOM: λ'ya göre polinomlar ve kökleri.

Karakteristik polinom det(λI - A) bir polinomdur. Bu dosya onu hesaplamak ve köklerini
(özdeğerleri) bulmak için gereken her şeyi elle yapar. Hazır kütüphane yok.

İçindekiler:
  1. Polinom sınıfı: katsayılar, toplama, çıkarma, çarpma, değer hesaplama
  2. Polinom bölmesi (uzun bölme) ve ebob
  3. Kök bulma:
       a) Rasyonel kök teoremi → tam/kesirli kökler (ders matrislerinin hepsi böyle)
       b) Geriye 2. derece çarpan kalırsa → diskriminant formülü (√ ya da karmaşık kök)
       c) Daha yüksek derece kalırsa → sayısal yaklaşım (Durand-Kerner yöntemi)
"""

from fractions import Fraction

from cekirdek.sayilar import ekok_listesi, karekok_ayir, kesir


# =============================================================================
# 1. POLİNOM SINIFI
#    Katsayılar düşük dereceden yükseğe tutulur:
#    [a0, a1, a2]  →  a0 + a1·λ + a2·λ²
# =============================================================================

class Polinom:

    def __init__(self, katsayilar):
        k = [kesir(a) for a in katsayilar]
        while len(k) > 1 and k[-1] == 0:      # baştaki sıfırları at: 0·λ³ + ... → derece düşer
            k.pop()
        self.k = k or [Fraction(0)]

    @staticmethod
    def lam():
        """λ polinomunun kendisi: 0 + 1·λ"""
        return Polinom([0, 1])

    @staticmethod
    def yap(x):
        """Sayıyı sabit polinoma çevirir (5 → 5), polinomsa olduğu gibi bırakır."""
        return x if isinstance(x, Polinom) else Polinom([x])

    # --- temel bilgiler ---
    def derece(self):
        return 0 if self.sifir_mi() else len(self.k) - 1

    def bas_katsayi(self):
        return self.k[-1]

    def sifir_mi(self):
        return len(self.k) == 1 and self.k[0] == 0

    def sabit_mi(self):
        return len(self.k) == 1

    def deger(self, x):
        """p(x) değerini Horner yöntemiyle hesaplar: a0 + x(a1 + x(a2 + ...))"""
        sonuc = 0
        for a in reversed(self.k):
            sonuc = sonuc * x + a
        return sonuc

    def turev(self):
        return Polinom([i * a for i, a in enumerate(self.k)][1:] or [0])

    # --- aritmetik ---
    def __add__(self, diger):
        if not isinstance(diger, (int, Fraction, Polinom)):
            return NotImplemented
        diger = Polinom.yap(diger)
        n = max(len(self.k), len(diger.k))
        a = self.k + [0] * (n - len(self.k))
        b = diger.k + [0] * (n - len(diger.k))
        return Polinom([x + y for x, y in zip(a, b)])

    __radd__ = __add__

    def __neg__(self):
        return Polinom([-a for a in self.k])

    def __sub__(self, diger):
        return self + (-Polinom.yap(diger))

    def __rsub__(self, diger):
        return Polinom.yap(diger) - self

    def __mul__(self, diger):
        if not isinstance(diger, (int, Fraction, Polinom)):
            return NotImplemented               # ör. λ · Matris → Matris.__rmul__ çalışsın
        diger = Polinom.yap(diger)
        sonuc = [Fraction(0)] * (len(self.k) + len(diger.k) - 1)
        for i, a in enumerate(self.k):           # (Σ aᵢλⁱ)(Σ bⱼλʲ) = Σ aᵢbⱼ λ^(i+j)
            for j, b in enumerate(diger.k):
                sonuc[i + j] += a * b
        return Polinom(sonuc)

    __rmul__ = __mul__

    def __truediv__(self, sayi):
        """Sadece bir SAYIYA bölme (polinom bölmesi için bol() kullanılır)."""
        return Polinom([a / sayi for a in self.k])

    def __pow__(self, us):
        sonuc = Polinom([1])
        for _ in range(us):
            sonuc = sonuc * self
        return sonuc

    def __eq__(self, diger):
        if isinstance(diger, (int, Fraction, Polinom)):
            return self.k == Polinom.yap(diger).k
        return NotImplemented

    def __hash__(self):
        return hash(tuple(self.k))

    def monik(self):
        """Baş katsayıyı 1 yapar: 2λ - 4 → λ - 2"""
        return self / self.bas_katsayi()

    def __repr__(self):
        return f"Polinom({self.k})"


# =============================================================================
# 2. POLİNOM BÖLMESİ VE EBOB
# =============================================================================

def bol(p, q):
    """p / q uzun bölmesi. Dönüş: (bölüm, kalan), p = q·bölüm + kalan."""
    p, q = Polinom.yap(p), Polinom.yap(q)
    if q.sifir_mi():
        raise ZeroDivisionError("sıfır polinoma bölme")
    kalan = Polinom(p.k)
    bolum = [Fraction(0)] * max(1, p.derece() - q.derece() + 1)
    while not kalan.sifir_mi() and kalan.derece() >= q.derece():
        fark = kalan.derece() - q.derece()
        c = kalan.bas_katsayi() / q.bas_katsayi()     # bölümün yeni terimi: c·λ^fark
        bolum[fark] = c
        kalan = kalan - q * Polinom([0] * fark + [c])
    return Polinom(bolum), kalan


def ebob(p, q):
    """İki polinomun en büyük ortak böleni (Öklid algoritması), baş katsayısı 1."""
    a, b = Polinom.yap(p), Polinom.yap(q)
    while not b.sifir_mi():
        a, b = b, bol(a, b)[1]
    return a if a.sifir_mi() else a.monik()


# =============================================================================
# 3a. RASYONEL KÖK TEOREMİ
#     Tam katsayılı a_n λⁿ + ... + a_0 polinomunun rasyonel kökleri p/q biçimindedir;
#     p, a_0'ı ve q, a_n'yi böler. Adayları tek tek deneriz; kök bulunca (λ - kök) ile
#     bölüp küçülen polinomda aramaya devam ederiz (katlı kökler böyle yakalanır).
# =============================================================================

def _bolenler(n):
    n = abs(int(n))
    return [d for d in range(1, n + 1) if n % d == 0]


def rasyonel_kokler(p):
    """Dönüş: ({kök: katlılık}, kalan_polinom). Kalan polinomun rasyonel kökü yoktur."""
    def tam_katsayili(q):
        # Katsayıları tam sayı yap (paydaların ekoku ile çarp; kökler değişmez)
        return q * ekok_listesi(a.denominator for a in q.k)

    p = tam_katsayili(Polinom.yap(p))
    kokler = {}

    def kok_ekle(r):
        nonlocal p
        kokler[r] = kokler.get(r, 0) + 1
        p = tam_katsayili(bol(p, Polinom([-r, 1]))[0])   # (λ - r) çarpanını ayır

    while p.derece() >= 1 and p.k[0] == 0:              # λ = 0 kökü (sabit terim 0)
        kok_ekle(Fraction(0))
    degisti = True
    while degisti and p.derece() >= 1:
        degisti = False
        for pay in _bolenler(p.k[0]):
            for payda in _bolenler(p.bas_katsayi()):
                for r in (Fraction(pay, payda), Fraction(-pay, payda)):
                    if p.derece() >= 1 and p.deger(r) == 0:
                        kok_ekle(r)
                        degisti = True
                        break
                if degisti:
                    break
            if degisti:
                break
    return kokler, p


# =============================================================================
# 3b. İKİNCİ DERECE ÇARPAN: aλ² + bλ + c = 0 → λ = (-b ± √Δ) / 2a
# =============================================================================

def ikinci_derece_kokler(p):
    """Rasyonel olmayan iki kökü verir. Dönüş: [(gerçek_kısım, sanal_mı, c, m, işaret), ...]
    Kök = gerçek_kısım ± c·√m  (sanal_mı ise ± c·√m·i)."""
    c0, b, a = p.k
    delta = b * b - 4 * a * c0
    gercek = -b / (2 * a)
    katsayi, m = karekok_ayir(abs(delta))
    katsayi = katsayi / (2 * abs(a))
    return [(gercek, delta < 0, katsayi, m, +1), (gercek, delta < 0, katsayi, m, -1)]


# =============================================================================
# 3c. SAYISAL KÖKLER (Durand-Kerner): sadece kapalı formda bulunamayan kökler için
# =============================================================================

def sayisal_kokler(p, tekrar=500):
    """Tüm kökleri karmaşık sayı olarak yaklaşık bulur."""
    p = Polinom.yap(p).monik()
    n = p.derece()
    if n < 1:
        return []
    katsayi = [complex(a) for a in p.k]

    def f(z):
        s = 0j
        for a in reversed(katsayi):
            s = s * z + a
        return s

    z = [(0.4 + 0.9j) ** i for i in range(n)]           # standart başlangıç noktaları
    for _ in range(tekrar):
        yeni = []
        for i in range(n):
            payda = 1
            for j in range(n):
                if i != j:
                    payda *= z[i] - z[j]
            yeni.append(z[i] - f(z[i]) / payda)
        z = yeni
    return sorted(z, key=lambda w: (round(w.real, 9), w.imag))
