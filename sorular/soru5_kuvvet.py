"""Soru 5: Simetrik olmayan matris ve Aᵏ"""

from cekirdek.matris import Matris
from cekirdek.kosegenlestirme import kosegenlestir
from cekirdek.uygulamalar import kuvvet_goster


def coz():
    A = Matris([[2, -1, 1], [-2, 2, -3], [-2, -2, 1]])
    r = kosegenlestir(A)
    kuvvet_goster(A, r)


BILGI = dict(
    baslik="Soru 5: Simetrik olmayan matris ve Aᵏ",
    kaynak="Kitap 6.1, Alıştırma 8(b), kitap s. 230 (PDF s. 236); Aᵏ kısmı ek",
    metin=r"""$$A = \begin{bmatrix} 2 & -1 & 1\\ -2 & 2 & -3\\ -2 & -2 & 1\end{bmatrix}$$
Özdeğer ve özvektörleri bulun, $P^{-1}AP = D$ olacak şekilde P bulun ve $A^k$ için genel formül yazın.""",
    neden="Üç farklı özdeğer (−1, 2, 4), dik olmayan özvektörler, köşegenleştirmenin kuvvet alma uygulaması.",
    fonk=coz,
)
