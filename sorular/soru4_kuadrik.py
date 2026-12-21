"""Soru 4: Kuadrik yüzeyin standart denklemi"""

import sympy as sp

from cekirdek.kosegenlestirme import kosegenlestir
from cekirdek.uygulamalar import kuadrik_tur
from cekirdek.yardimci import L, baslik, formul, sagla, yaz


def coz():
    x, y, z = sp.symbols("x y z")
    sol = 2*x**2 + 2*y**2 + 4*z**2 + 2*x*y - 2*y*z - 2*z*x
    sag = sp.Integer(7)
    baslik("Adım 0: Matris formuna yazma")
    yaz("Köşegene kare terimlerin katsayıları, köşegen dışına çapraz terim katsayısının **yarısı** yazılır "
        "($2xy \\to A_{12} = A_{21} = 1$).")
    A = sp.Matrix([[2, 1, -1], [1, 2, -1], [-1, -1, 4]])
    Xv = sp.Matrix([x, y, z])
    formul("X^TAX = " + L(Xv.T) + L(A) + L(Xv) + " = 7")
    sagla(sp.expand((Xv.T * A * Xv)[0] - sol) == 0, "$X^TAX$ açılınca verilen denklemin sol tarafı çıkıyor.")
    r = kosegenlestir(A)
    baslik("Döndürme: X = QY")
    ys = sp.symbols("y1:4")
    Y = sp.Matrix(ys)
    yaz("$X = QY$ konursa $X^TAX = Y^T(Q^TAQ)Y = Y^TDY = \\lambda_1y_1^2 + \\lambda_2y_2^2 + \\lambda_3y_3^2$:")
    yeni = sp.expand((Y.T * r["D"] * Y)[0])
    formul(L(yeni) + " = 7")
    kontrol = sp.expand((Xv.T * A * Xv)[0].subs(dict(zip([x, y, z], r["P"] * Y)), simultaneous=True))
    sagla(sp.simplify(kontrol - yeni) == 0, "$X = QY$ yerine konunca çapraz terimler ($y_iy_j$) gerçekten kayboluyor.")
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
