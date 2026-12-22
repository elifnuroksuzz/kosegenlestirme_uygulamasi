"""ÜSTEL TOPLAM: Σ katsayı · cⱼ · e^(λt)   ve   Σ katsayı · λᵏ  biçimindeki ifadeler.

Köşegenleştirmenin uygulamalarında elemanlar artık sadece sayı değildir:
  * X' = AX çözümü:  x₁(t) = 2c₁e^(2t) - c₂e^(-t)  gibi
  * e^(At) matrisi:  e^(At) = P e^(Dt) P⁻¹  elemanları e^(λt)'lerin toplamı
  * Aᵏ formülü:      Aᵏ = P Dᵏ P⁻¹       elemanları λᵏ'lerin toplamı
Bunları tutmak için bir sözlük yeterli: anahtar (λ, j), değer katsayı.
  j = sabitin numarası (c₁, c₂, ...); sabit yoksa j = None.

Türev kuralı çok basit:  d/dt [a·e^(λt)] = a·λ·e^(λt)  → her katsayı λ ile çarpılır.
t = 0'da e^(λ·0) = 1 olduğu için değer, katsayıların toplamıdır.
"""

from fractions import Fraction

from cekirdek.sayilar import kesir


class UstelToplam:

    def __init__(self, terimler=None):
        # {(λ, j): katsayı}; sıfır katsayılar atılır
        self.t = {a: kesir(c) for a, c in (terimler or {}).items() if c != 0}

    @staticmethod
    def terim(lam, katsayi=1, sabit=None):
        """Tek terim: katsayi · c_sabit · e^(lam·t)"""
        return UstelToplam({(kesir(lam), sabit): katsayi})

    # --- toplama ve sayıyla çarpma ---
    def __add__(self, diger):
        if isinstance(diger, (int, Fraction)) and diger == 0:
            return self
        sonuc = dict(self.t)
        for a, c in diger.t.items():
            sonuc[a] = sonuc.get(a, 0) + c
        return UstelToplam(sonuc)

    __radd__ = __add__

    def __neg__(self):
        return UstelToplam({a: -c for a, c in self.t.items()})

    def __sub__(self, diger):
        return self + (-diger)

    def __rsub__(self, diger):
        return (-self) + diger

    def __mul__(self, sayi):
        if isinstance(sayi, UstelToplam):
            raise TypeError("iki üstel toplam çarpılmaz")
        return UstelToplam({a: c * sayi for a, c in self.t.items()})

    __rmul__ = __mul__

    def __eq__(self, diger):
        if isinstance(diger, (int, Fraction)) and diger == 0:
            return not self.t
        if isinstance(diger, UstelToplam):
            return (self - diger).t == {}
        return NotImplemented

    def __hash__(self):
        return hash(frozenset(self.t.items()))

    # --- türev ve değer hesaplama ---
    # Ne işe yarar: Türev: her e^(λt) teriminin katsayısını λ ile çarpar.
    def turev(self):
        """d/dt: her terimin katsayısı λ ile çarpılır."""
        return UstelToplam({(l, j): c * l for (l, j), c in self.t.items()})

    def t_sifirda(self):
        """t = 0 değeri. Sabitler (c₁, c₂ ...) kaldığı için {j: katsayı} döner."""
        sonuc = {}
        for (l, j), c in self.t.items():
            sonuc[j] = sonuc.get(j, 0) + c
        return {j: c for j, c in sonuc.items() if c != 0}

    def sabitleri_koy(self, degerler):
        """c₁, c₂, ... yerine sayıları koyar: c_j → degerler[j]"""
        sonuc = UstelToplam()
        for (l, j), c in self.t.items():
            sonuc = sonuc + UstelToplam({(l, None): c * degerler[j]})
        return sonuc

    def k_icin(self, k):
        """Aᵏ yorumunda: Σ katsayı·λᵏ değerini k sayısı için hesaplar."""
        toplam = Fraction(0)
        for (l, _), c in self.t.items():
            toplam += c * l ** k
        return toplam

    def sirali_terimler(self):
        """Ekrana yazarken sabit numarasına, sonra λ'ya göre sıralı."""
        return sorted(self.t.items(), key=lambda x: (-1 if x[0][1] is None else x[0][1], x[0][0]))

    def __repr__(self):
        return f"UstelToplam({self.t})"
