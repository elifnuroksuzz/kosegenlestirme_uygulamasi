"""Soru 2: 3. mertebe denklemi sisteme çevirme"""

import sympy as sp

from cekirdek.kosegenlestirme import kosegenlestir
from cekirdek.uygulamalar import ode_goster
from cekirdek.yardimci import L, baslik, formul, sagla, t, yaz


def coz():
    baslik("Adım 0: Denklemi sisteme çevirme")
    yaz("Yeni değişkenler: $x_1 = y,\\; x_2 = y',\\; x_3 = y''$. O zaman:")
    formul(r"x_1' = x_2,\qquad x_2' = x_3,\qquad x_3' = y''' = -2y + y' + 2y'' = -2x_1 + x_2 + 2x_3")
    A = sp.Matrix([[0, 1, 0], [0, 0, 1], [-2, 1, 2]])
    formul("X' = AX,\\qquad A = " + L(A))
    r = kosegenlestir(A)
    X, _ = ode_goster(A, r)
    baslik("Asıl denklemin çözümü")
    y = X[0]
    formul("y = x_1 = " + L(y))
    yfark = sp.expand(y.diff(t, 3) - 2 * y.diff(t, 2) - y.diff(t) + 2 * y)
    sagla(yfark == 0, "$y''' - 2y'' - y' + 2y = 0$ sağlanıyor.")
    yaz("Not: özdeğerler, $\\lambda^3 - 2\\lambda^2 - \\lambda + 2 = 0$ **karakteristik denkleminin** kökleriyle aynı.")


BILGI = dict(
    baslik="Soru 2: 3. mertebe denklemi sisteme çevirme",
    kaynak="Kitap 6.2, Alıştırma 7'nin 3x3 hâli; aslı kitap s. 244 (PDF s. 250)",
    metin=r"""$$y''' - 2y'' - y' + 2y = 0$$
denklemini birinci mertebeden bir sisteme çevirip köşegenleştirme ile genel çözümünü bulun.""",
    neden="Tek bir yüksek mertebe denklemin 3x3 matris problemine dönüşmesi. Özdeğerler = karakteristik denklemin kökleri.",
    fonk=coz,
)
