"""Soru 4: Kuadrik yüzeyin standart denklemi"""

from fractions import Fraction

from cekirdek.kosegenlestirme import kosegenlestir
from cekirdek.matris import Matris
from cekirdek.uygulamalar import kuadrik_tur
from cekirdek.yardimci import L, baslik, formul, sagla, yaz

# Verilen denklemin sol tarafı: her terimin katsayısı (x², y², z², xy, yz, zx)
SOL_TARAF = {"x^2": 2, "y^2": 2, "z^2": 4, "xy": 2, "yz": -2, "zx": -2}
SAG_TARAF = Fraction(7)


def karesel_form_katsayilari(A):
    """XᵀAX'i açar: köşegen → kare terimler, Aᵢⱼ + Aⱼᵢ → çapraz terimler."""
    return {"x^2": A[0, 0], "y^2": A[1, 1], "z^2": A[2, 2],
            "xy": A[0, 1] + A[1, 0], "yz": A[1, 2] + A[2, 1], "zx": A[0, 2] + A[2, 0]}


def coz():
    sag = SAG_TARAF
    baslik("Adım 0: Matris formuna yazma")
    yaz("Köşegene kare terimlerin katsayıları, köşegen dışına çapraz terim katsayısının **yarısı** yazılır "
        "($2xy \\to A_{12} = A_{21} = 1$).")
    A = Matris([[2, 1, -1], [1, 2, -1], [-1, -1, 4]])
    Xv = Matris.vektor(["x", "y", "z"])
    formul("X^TAX = " + L(Xv.T) + L(A) + L(Xv) + " = 7")
    sagla(karesel_form_katsayilari(A) == SOL_TARAF,
          "$X^TAX$ açılınca verilen denklemin sol tarafı çıkıyor (her terimin katsayısı tek tek karşılaştırıldı).")
    r = kosegenlestir(A)
    baslik("Döndürme: X = QY")
    yaz("$X = QY$ konursa $X^TAX = Y^T(Q^TAQ)Y = Y^TDY = \\lambda_1y_1^2 + \\lambda_2y_2^2 + \\lambda_3y_3^2$:")
    yeni = " + ".join(f"{L(l) if l != 1 else ''}y_{{{i+1}}}^2" for i, l in enumerate(r["ozd"]))
    formul(yeni + " = 7")
    QtAQ = r["P"].T * A * r["P"]
    capraz_sifir = all(QtAQ[i, j] == 0 for i in range(3) for j in range(3) if i != j)
    sagla(capraz_sifir, "$Q^TAQ$'nun köşegen dışı elemanları 0 → $X = QY$ yerine konunca çapraz terimler "
          "($y_iy_j$) gerçekten kayboluyor.")
    standart = " + ".join(f"\\frac{{y_{i+1}^2}}{{{L(sag / l)}}}" for i, l in enumerate(r["ozd"]))
    formul(standart + " = 1")
    tur = kuadrik_tur(r["ozd"], sag)
    yaz(f"Tüm özdeğerler pozitif → yüzey bir **{tur}**. Yarı eksenler: "
        + ", ".join(f"$a_{i+1} = \\sqrt{{{L(sag / l)}}}$" for i, l in enumerate(r["ozd"]))
        + ". Eksen yönleri Q'nun sütunları.")


BILGI = dict(
    baslik="Soru 4: Kuadrik yüzeyin standart denklemi",
    kaynak="Kitap 6.2, Alıştırma 5(a), kitap s. 244 (PDF s. 250)",
    metin=r"""$$2x^2 + 2y^2 + 4z^2 + 2xy - 2yz - 2zx = 7$$
yüzeyinin standart denklemini yazın ve yüzeyin türünü belirleyin.""",
    neden="Özdeğerler farklı (1, 2, 5), bu yüzden Gram-Schmidt gerekmiyor ama diklik otomatik geliyor. "
          "Sonuç: elipsoid. Örnek 6.2.4'teki silindirden farklı bir yüzey.",
    fonk=coz,
)
