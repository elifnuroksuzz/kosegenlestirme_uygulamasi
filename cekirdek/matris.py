"""MATRİS: kendi yazdığımız matris sınıfı.

Elemanlar kesir (Fraction), polinom (λI - A için) ya da kök (c·√m, Q matrisi için) olabilir.
Toplama ve çarpma her tür için aynı formülle çalışır; bu yüzden aynı determinant kodu hem
sayı matrisinde hem de λ'lı matriste kullanılır. Hazır kütüphane yok.

İçindekiler:
  1. Matris kurma (liste, birim matris, sıfır matris, köşegen matris, sütunlardan)
  2. Eleman / satır / sütun erişimi
  3. Toplama, çıkarma, çarpma, kuvvet, transpoz, iz
  4. Determinant (kofaktör açılımı) ve minör
  5. İç çarpım
(Gauss-Jordan, rank ve ters matris satir_indirgeme.py dosyasında.)
"""

from fractions import Fraction

from cekirdek.sayilar import kesir


def _sayi(x):
    """int → Fraction; diğer türler (Fraction, Polinom, Kok, metin) olduğu gibi kalır."""
    return Fraction(x) if isinstance(x, int) else x


def sifir_mi(x):
    """Bir eleman sıfır mı? (Fraction, Polinom ve Kok için çalışır.)"""
    return x == 0


class Matris:

    # =========================================================================
    # 1. MATRİS KURMA
    # =========================================================================

    def __init__(self, satirlar):
        self.v = [[_sayi(x) for x in satir] for satir in satirlar]
        self.satir_sayisi = len(self.v)
        self.sutun_sayisi = len(self.v[0]) if self.v else 0

    @staticmethod
    def vektor(elemanlar):
        """Sütun vektörü (n x 1 matris)."""
        return Matris([[x] for x in elemanlar])

    @staticmethod
    def birim(n):
        return Matris([[1 if i == j else 0 for j in range(n)] for i in range(n)])

    @staticmethod
    def sifir(n, m=None):
        return Matris([[0] * (n if m is None else m) for _ in range(n)])

    @staticmethod
    def kosegen(liste):
        """Köşegeninde verilen elemanlar olan matris: D = diag(λ₁, λ₂, ...)"""
        n = len(liste)
        return Matris([[liste[i] if i == j else 0 for j in range(n)] for i in range(n)])

    @staticmethod
    def sutunlardan(vektorler):
        """[P₁ P₂ ... ] : vektörleri yan yana koyar."""
        n = vektorler[0].satir_sayisi
        return Matris([[v[i] for v in vektorler] for i in range(n)])

    def kopya(self):
        return Matris([satir[:] for satir in self.v])

    # =========================================================================
    # 2. ERİŞİM
    #    M[i, j] → eleman,  v[i] → vektörün i. elemanı (n x 1 matris için)
    # =========================================================================

    def __getitem__(self, yer):
        if isinstance(yer, tuple):
            i, j = yer
            return self.v[i][j]
        return self.v[yer][0] if self.sutun_sayisi == 1 else self.v[0][yer]

    def __setitem__(self, yer, deger):
        if isinstance(yer, tuple):
            i, j = yer
            self.v[i][j] = _sayi(deger)
        elif self.sutun_sayisi == 1:
            self.v[yer][0] = _sayi(deger)
        else:
            self.v[0][yer] = _sayi(deger)

    def __len__(self):
        return self.satir_sayisi * self.sutun_sayisi

    def __iter__(self):
        """Tüm elemanlar, satır satır."""
        for satir in self.v:
            yield from satir

    def satir_al(self, i):
        return self.v[i][:]

    def satir_koy(self, i, liste):
        self.v[i] = [_sayi(x) for x in liste]

    def sutun_al(self, j):
        return [satir[j] for satir in self.v]

    def sutun_koy(self, j, liste):
        for i, x in enumerate(liste):
            self.v[i][j] = _sayi(x)

    def sutun(self, j):
        """j. sütun, vektör olarak."""
        return Matris.vektor(self.sutun_al(j))

    def satir_degistir(self, i, j):
        self.v[i], self.v[j] = self.v[j], self.v[i]

    def kare_mi(self):
        return self.satir_sayisi == self.sutun_sayisi

    def uygula(self, f):
        """Her elemana f fonksiyonunu uygular."""
        return Matris([[f(x) for x in satir] for satir in self.v])

    def tum_sifir_mi(self):
        return all(sifir_mi(x) for x in self)

    # =========================================================================
    # 3. TEMEL İŞLEMLER
    # =========================================================================

    def __add__(self, diger):
        return Matris([[a + b for a, b in zip(r1, r2)] for r1, r2 in zip(self.v, diger.v)])

    def __sub__(self, diger):
        return Matris([[a - b for a, b in zip(r1, r2)] for r1, r2 in zip(self.v, diger.v)])

    def __neg__(self):
        return self.uygula(lambda x: -x)

    def __mul__(self, diger):
        """Matris · matris ya da matris · sayı.
        (AB)ᵢⱼ = Σₖ Aᵢₖ·Bₖⱼ  (i. satır ile j. sütunun iç çarpımı)"""
        if not isinstance(diger, Matris):
            return self.uygula(lambda x: x * diger)
        if self.sutun_sayisi != diger.satir_sayisi:
            raise ValueError("çarpım için boyutlar uyuşmuyor")
        sonuc = []
        for i in range(self.satir_sayisi):
            satir = []
            for j in range(diger.sutun_sayisi):
                toplam = 0
                for k in range(self.sutun_sayisi):
                    toplam = toplam + self.v[i][k] * diger.v[k][j]
                satir.append(toplam)
            sonuc.append(satir)
        return Matris(sonuc)

    def __rmul__(self, sayi):
        return self.uygula(lambda x: sayi * x)

    def __truediv__(self, sayi):
        return self.uygula(lambda x: x / sayi)

    def __pow__(self, us):
        """Aᵏ = A·A·...·A (k tane)"""
        sonuc = Matris.birim(self.satir_sayisi)
        for _ in range(us):
            sonuc = sonuc * self
        return sonuc

    def __eq__(self, diger):
        if not isinstance(diger, Matris):
            return NotImplemented
        if (self.satir_sayisi, self.sutun_sayisi) != (diger.satir_sayisi, diger.sutun_sayisi):
            return False
        return all(sifir_mi(a - b) for a, b in zip(self, diger))

    @property
    def T(self):
        """Transpoz: satırlar sütun olur, (Aᵀ)ᵢⱼ = Aⱼᵢ"""
        return Matris([[self.v[i][j] for i in range(self.satir_sayisi)] for j in range(self.sutun_sayisi)])

    def iz(self):
        """Köşegen elemanların toplamı."""
        toplam = 0
        for i in range(self.satir_sayisi):
            toplam = toplam + self.v[i][i]
        return toplam

    # =========================================================================
    # 4. DETERMİNANT (kofaktör açılımı)
    #    det A = Σⱼ (-1)^(1+j) · a₁ⱼ · det(M₁ⱼ)     (birinci satıra göre)
    #    M₁ⱼ: 1. satır ve j. sütun silinince kalan minör matris.
    #    Aynı kod λI - A (elemanları polinom) için de çalışır → karakteristik polinom.
    # =========================================================================

    def minor(self, i, j):
        """i. satırı ve j. sütunu silinmiş matris."""
        return Matris([satir[:j] + satir[j + 1:] for r, satir in enumerate(self.v) if r != i])

    def det(self):
        if not self.kare_mi():
            raise ValueError("determinant sadece kare matriste tanımlı")
        n = self.satir_sayisi
        if n == 1:
            return self.v[0][0]
        if n == 2:
            return self.v[0][0] * self.v[1][1] - self.v[0][1] * self.v[1][0]
        toplam = 0
        for j in range(n):
            a = self.v[0][j]
            if sifir_mi(a):                     # sıfır elemanın terimi zaten 0
                continue
            isaret = 1 if j % 2 == 0 else -1
            toplam = toplam + isaret * a * self.minor(0, j).det()
        return toplam

    def __repr__(self):
        return f"Matris({self.v})"


# =============================================================================
# 5. İÇ ÇARPIM:  <u, v> = u₁v₁ + u₂v₂ + ... + uₙvₙ
# =============================================================================

def ic_carpim_degeri(u, v):
    toplam = 0
    for a, b in zip(u, v):
        toplam = toplam + a * b
    return toplam


def kesir_matrisi(M):
    """Tüm elemanları Fraction olan kopya."""
    return M.uygula(kesir)
