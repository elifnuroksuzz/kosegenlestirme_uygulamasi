"""Soru 3: Gram-Schmidt gerektiren simetrik matris"""

from cekirdek.matris import Matris
from cekirdek.kosegenlestirme import kosegenlestir, ozet_goster


def coz():
    S = Matris([[3, 2, 4], [2, 0, 2], [4, 2, 3]])
    r = kosegenlestir(S, ad="S")
    ozet_goster(r)


BILGI = dict(
    baslik="Soru 3: Gram-Schmidt gerektiren simetrik matris",
    kaynak="Kitapta yok, alternatif soru",
    metin=r"""$$S = \begin{bmatrix} 3 & 2 & 4\\ 2 & 0 & 2\\ 4 & 2 & 3\end{bmatrix}$$
matrisini ortogonal bir Q matrisi ile köşegenleştirin ve $Q^TSQ = D$ olduğunu gösterin.""",
    neden="Çift katlı özdeğer ($\\lambda = -1$) aynı düzlemden dik olmayan iki özvektör veriyor → Gram-Schmidt şart. "
          "Hocanın istediği tüm sağlamalar (iz, iç çarpımlar, $Q^TQ = I$) burada var.",
    fonk=coz,
)
