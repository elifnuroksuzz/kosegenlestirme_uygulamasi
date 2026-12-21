"""SAYILAR: kesirler ve karekökler.

Bu dosyada hazır bir matematik kütüphanesi YOK. Sadece Python'un kendi içinde gelen iki modül var:
  * fractions.Fraction → tam kesir aritmetiği. 1/3 hiçbir zaman 0.3333 olmaz, yuvarlama hatası çıkmaz.
  * math              → yalnızca ebob (gcd) ve tam sayı karekökü (isqrt) için.

İçindekiler:
  1. Sayı okuma (kullanıcının yazdığı "1/2", "-3", "0.5")
  2. Ebob / ekok yardımcıları
  3. Karekök ayırma: √q = c·√m
  4. Kok sınıfı: c·√m biçimindeki sayılar (normalizasyonda çıkan 1/√3 gibi değerler)
"""

import math
from fractions import Fraction


# =============================================================================
# 1. SAYI OKUMA
# =============================================================================

def kesir(x):
    """int, str ya da Fraction'ı Fraction'a çevirir. (Hesapların hepsi Fraction ile yapılır.)"""
    return x if isinstance(x, Fraction) else Fraction(x)


def sayi_oku(metin):
    """Kullanıcının yazdığı tek bir sayıyı okur: '3', '-2', '1/2', '0.25'."""
    s = metin.strip().replace("−", "-").replace(",", ".")
    if "sqrt" in s or "√" in s:
        raise ValueError("kök (√) içeren giriş desteklenmiyor; tam sayı, kesir (1/2) ya da ondalık yazın")
    try:
        return Fraction(s)      # Fraction('1/2'), Fraction('0.25') = 1/4, Fraction('-3')
    except (ValueError, ZeroDivisionError):
        raise ValueError(f"'{metin.strip()}' bir sayı değil") from None


# =============================================================================
# 2. EBOB / EKOK
# =============================================================================

def ebob_listesi(sayilar):
    """Tam sayıların en büyük ortak böleni (hepsi 0 ise 0)."""
    g = 0
    for a in sayilar:
        g = math.gcd(g, int(a))
    return g


def ekok_listesi(sayilar):
    """Tam sayıların en küçük ortak katı."""
    e = 1
    for a in sayilar:
        a = abs(int(a))
        if a:
            e = e * a // math.gcd(e, a)
    return e


# =============================================================================
# 3. KAREKÖK AYIRMA:  √q = c·√m   (m kare çarpanı olmayan tam sayı)
# =============================================================================

def karekok_ayir(q):
    """√q'yu c·√m biçimine getirir. Örnek: √12 = 2√3,  √(1/2) = (1/2)√2.

    Yöntem: √(a/b) = √(a·b) / b. Sonra a·b'nin içindeki tam kareleri dışarı çıkarırız
    (2², 3², 4², ... ile bölünebildiği sürece böleriz)."""
    q = kesir(q)
    if q < 0:
        raise ValueError("negatif sayının reel karekökü yok")
    if q == 0:
        return Fraction(0), 1
    a, b = q.numerator, q.denominator
    ic = a * b                      # √(a/b) = √(a·b) / b
    dis = 1
    d = 2
    while d * d <= ic:
        while ic % (d * d) == 0:     # d² çarpanını dışarı al
            ic //= d * d
            dis *= d
        d += 1
    return Fraction(dis, b), ic


# =============================================================================
# 4. KOK SINIFI:  c·√m
#    Q matrisinin elemanları (ör. -1/√2, 1/√6) bu biçimdedir. Aynı √m'yi taşıyan
#    sayılar toplanabilir; Q'nun bir sütunundaki bütün elemanlar aynı √m'yi taşıdığı için
#    QᵀQ ve QᵀAQ çarpımları tam olarak hesaplanabilir.
# =============================================================================

def kok_yap(c, m):
    """c·√m sayısını kurar; m = 1 ise (kök kalmadıysa) düz Fraction döndürür."""
    c = kesir(c)
    if c == 0 or m == 1:
        return c
    return Kok(c, m)


def karekok(q):
    """√q sayısı (Fraction ya da Kok)."""
    c, m = karekok_ayir(q)
    return kok_yap(c, m)


class Kok:
    """c·√m sayısı. c bir kesir, m kare çarpanı olmayan pozitif tam sayı (m > 1)."""

    def __init__(self, c, m):
        self.c = kesir(c)
        self.m = int(m)

    # --- yardımcı: bir sayıyı (c, m) çiftine çevir ---
    @staticmethod
    def _cift(x):
        if isinstance(x, Kok):
            return x.c, x.m
        return kesir(x), 1

    # --- toplama / çıkarma: sadece aynı √m taşıyanlar toplanabilir ---
    def __add__(self, diger):
        if isinstance(diger, (int, Fraction)) and diger == 0:
            return self
        c2, m2 = Kok._cift(diger)
        if m2 != self.m:
            raise ValueError("farklı kökler (√{} ve √{}) toplanamaz".format(self.m, m2))
        return kok_yap(self.c + c2, self.m)

    __radd__ = __add__

    def __neg__(self):
        return Kok(-self.c, self.m)

    def __sub__(self, diger):
        return self + (-diger)

    def __rsub__(self, diger):
        return (-self) + diger

    # --- çarpma / bölme:  c√m · d√n = c·d·√(m·n)  ---
    def __mul__(self, diger):
        c2, m2 = Kok._cift(diger)
        dis, ic = karekok_ayir(self.m * m2)
        return kok_yap(self.c * c2 * dis, ic)

    __rmul__ = __mul__

    def __truediv__(self, diger):
        c2, m2 = Kok._cift(diger)
        # 1/(d√n) = √n / (d·n)
        return self * kok_yap(1 / (c2 * m2), m2)

    def __rtruediv__(self, diger):
        # a / (c√m) = a·√m / (c·m)
        return kesir(diger) * kok_yap(1 / (self.c * self.m), self.m)

    # --- karşılaştırma ---
    def __eq__(self, diger):
        if isinstance(diger, Kok):
            return self.c == diger.c and self.m == diger.m
        return isinstance(diger, (int, Fraction)) and self.c == 0 and diger == 0

    def __hash__(self):
        return hash((self.c, self.m))

    def __float__(self):
        return float(self.c) * math.sqrt(self.m)

    def __lt__(self, diger):
        return float(self) < float(diger)

    def __gt__(self, diger):
        return float(self) > float(diger)

    def __repr__(self):
        return f"{self.c}*sqrt({self.m})"
