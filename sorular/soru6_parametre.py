"""Soru 6: Parametreli matris (k ne olmalı?)"""

from fractions import Fraction

from cekirdek.kosegenlestirme import carpanlari, karakteristik_polinom, kosegenlestir, ozet_goster
from cekirdek.latex import ikinci_derece_kok_yazi
from cekirdek.matris import Matris
from cekirdek.polinom import Polinom, ikinci_derece_kokler
from cekirdek.sunum import basari, onek
from cekirdek.yardimci import L, baslik, formul, sagla, yaz


def A_k(k):
    """k parametresine sayı verilince A matrisi."""
    return Matris([[3, -1, 1], [0, 2, k], [0, 1, -1]])


def beklenen_polinom(k):
    """Elle bulduğumuz sonuç: (λ - 3)(λ² - λ - (2 + k))"""
    return Polinom([-3, 1]) * Polinom([-(2 + k), -1, 1])


def coz():
    # k bir harf olduğu için bu adımlar tahtadaki gibi elle yazılır;
    # doğruluğu k'ya sayılar verilerek kontrol edilir.
    baslik("Adım 1: k'ya bağlı karakteristik polinom")
    M = Matris([[r"\lambda - 3", "1", "-1"], ["0", r"\lambda - 2", "-k"], ["0", "-1", r"\lambda + 1"]])
    formul(r"\lambda I - A = " + L(M))
    yaz("Birinci sütunda sıfır olmayan tek eleman var → **birinci sütuna göre** açmak en kısa yol:")
    formul(r"\det(\lambda I - A) = \left(\lambda - 3\right)"
           r"\begin{vmatrix}\lambda - 2 & -k \\ -1 & \lambda + 1\end{vmatrix}"
           r" = \left(\lambda - 3\right)\left(\lambda^{2} - \lambda - 2 - k\right)")
    # Kontrol: sonuç k'ya göre 1. dereceden; birkaç k değerinde tutuyorsa her k için doğrudur.
    deneme = [Fraction(d) for d in (-3, -1, 0, 2, 5)]
    sagla(all(karakteristik_polinom(A_k(d)) == beklenen_polinom(d) for d in deneme),
          "Açılım doğru: $k = -3, -1, 0, 2, 5$ için determinant doğrudan hesaplandı, hepsinde aynı polinom çıktı.")

    baslik("Adım 2: Üç farklı reel özdeğer koşulu")
    yaz("Bir özdeğer her k için $\\lambda_1 = 3$. Diğer ikisi $\\lambda^2 - \\lambda - (2 + k) = 0$ denkleminin kökleri. İki koşul:")
    formul(r"\text{(i) iki farklı reel kök: } \Delta = 1 + 4(2 + k) = 4k + 9 > 0 \;\Rightarrow\; k > -\tfrac{9}{4}")
    formul(r"\text{(ii) 3 bu denklemin kökü olmamalı: } 3^2 - 3 - (2 + k) = 4 - k \ne 0 \;\Rightarrow\; k \ne 4")
    basari("**Cevap:** $k > -\\dfrac{9}{4}$ ve $k \\ne 4$.")

    tablo = "| k | özdeğerler | durum |\n|:-:|:-:|:-:|\n"
    for kd in [Fraction(-3), Fraction(-9, 4), Fraction(0), Fraction(4), Fraction(6)]:
        kokler, kalan = carpanlari(karakteristik_polinom(A_k(kd)))
        parca = [L(r, buyuk=False) + (f"\\,(\\times{m})" if m > 1 else "") for r, m in sorted(kokler.items())]
        karmasik = False
        if kalan.derece() == 2:                      # rasyonel olmayan iki kök
            ikinciler = ikinci_derece_kokler(kalan)
            karmasik = ikinciler[0][1]
            parca += [ikinci_derece_kok_yazi(*k) for k in ikinciler]
        if karmasik:
            durum = "karmaşık kök var ($k < -9/4$)"
        elif len(kokler) + (2 if kalan.derece() == 2 else 0) < 3:
            durum = "katlı özdeğer (sınır durumu)"
        else:
            durum = "✅ 3 farklı reel özdeğer"
        ozd_yazi = r",\; ".join(parca)
        tablo += f"| ${L(kd)}$ | ${ozd_yazi}$ | {durum} |\n"
    yaz("Birkaç k değeriyle kontrol:")
    yaz(tablo)

    baslik("Adım 3: k = 0 için köşegenleştirme")
    yaz("$k = 0$ koşulu sağlıyor (özdeğerler $-1, 2, 3$), o hâlde kesin köşegenleşir:")
    A0 = A_k(0)
    formul("A = " + L(A0))
    onek("k = 0 · ")
    r = kosegenlestir(A0)
    ozet_goster(r)
    onek()

    baslik("Sınır durumu: k = 4 köşegenleşir mi?")
    A4 = A_k(4)
    formul("A = " + L(A4))
    yaz("$k = 4$ için özdeğerler $-2, 3, 3$ (katlı). Aynı yöntemi uygulayalım:")
    onek("k = 4 · ")
    r4 = kosegenlestir(A4)
    onek()
    if r4 is not None:
        baslik("Sonuç: k = 4")
        yaz("**Sonuç:** Katlı özdeğer tek başına köşegenleşmeyi bozmaz, ama burada $\\lambda = 3$ için tek özvektör çıktığı için "
            "köşegenleşmiyor. Üç farklı özdeğer koşulu köşegenleşmeyi **garanti eder**; koşul sağlanmazsa ayrıca kontrol gerekir.")


BILGI = dict(
    baslik="Soru 6: Parametreli matris (k ne olmalı?)",
    kaynak="Kitap 6.1, Alıştırma 5, kitap s. 229 (PDF s. 235); köşegenleştirme kısmı ek",
    metin=r"""$$A = \begin{bmatrix} 3 & -1 & 1\\ 0 & 2 & k\\ 0 & 1 & -1\end{bmatrix}$$
(a) A'nın üç farklı reel özdeğeri olması için k ne olmalıdır?
(b) $k = 0$ için A'yı köşegenleştirin. (c) $k = 4$ için A köşegenleşir mi?""",
    neden="Hiç yapılmamış soru tipi: özdeğerlerin bir parametreye bağlı olması. Diskriminant + katlılık yorumu; "
          "koşul sağlanınca köşegenleşme garanti, sınırda bozuluyor.",
    fonk=coz,
)
