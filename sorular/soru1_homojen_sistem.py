"""Soru 1 (ANA SORU): Homojen diferansiyel denklem sistemi"""

from cekirdek.matris import Matris
from cekirdek.kosegenlestirme import kosegenlestir, ozet_goster
from cekirdek.uygulamalar import ode_goster


def coz():
    A = Matris([[4, -12, -3], [1, -3, -1], [1, -4, 0]])
    r = kosegenlestir(A)
    ode_goster(A, r, X0=Matris.vektor([1, 1, 1]))
    ozet_goster(r)


BILGI = dict(
    baslik="Soru 1 (ANA SORU): Homojen diferansiyel denklem sistemi",
    kaynak="Kitap 6.2, Alıştırma 6(c), kitap s. 244 (PDF s. 250); (b) şıkkı ek",
    metin=r"""
$$x_1' = 4x_1 - 12x_2 - 3x_3,\qquad x_2' = x_1 - 3x_2 - x_3,\qquad x_3' = x_1 - 4x_2$$
**(a)** Sistemin genel çözümünü köşegenleştirme ile bulun.
**(b)** $X(0) = (1, 1, 1)$ başlangıç koşulunu sağlayan çözümü bulun.""",
    neden="Simetrik olmayan matris ($Q^T$ kısayolu yok, $P^{-1}$ şart). Katlı özdeğer var ama yine de köşegenleşiyor. "
          "Henüz tahtada yapılmamış homojen sistem uygulaması.",
    fonk=coz,
)
