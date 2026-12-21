"""Soru 6: Parametreli matris (k ne olmalı?)"""

import sympy as sp

from cekirdek.sunum import basari, onek
from cekirdek.kosegenlestirme import kosegenlestir, ozet_goster
from cekirdek.yardimci import L, baslik, formul, lam, par, sagla, vmat, yaz


def coz():
    kp = sp.Symbol("k")
    A = sp.Matrix([[3, -1, 1], [0, 2, kp], [0, 1, -1]])
    baslik("Adım 1: k'ya bağlı karakteristik polinom")
    M = lam * sp.eye(3) - A
    formul(r"\lambda I - A = " + L(M))
    yaz("Birinci sütunda sıfır olmayan tek eleman var → **birinci sütuna göre** açmak en kısa yol:")
    ikinci = sp.expand(M.minor_submatrix(0, 0).det())
    formul(r"\det(\lambda I - A) = " + par(M[0, 0]) + vmat(M.minor_submatrix(0, 0))
           + " = " + par(M[0, 0]) + par(ikinci))
    p = sp.expand(M.det())
    sagla(sp.expand(p - M[0, 0] * ikinci) == 0, "Açılım doğru (sembolik kontrol).")

    baslik("Adım 2: Üç farklı reel özdeğer koşulu")
    yaz("Bir özdeğer her k için $\\lambda_1 = 3$. Diğer ikisi $\\lambda^2 - \\lambda - (2 + k) = 0$ denkleminin kökleri. İki koşul:")
    disk = sp.expand(1 + 4 * (2 + kp))
    formul(r"\text{(i) iki farklı reel kök: } \Delta = 1 + 4(2 + k) = " + L(disk) + r" > 0 \;\Rightarrow\; k > -\tfrac{9}{4}")
    formul(r"\text{(ii) 3 bu denklemin kökü olmamalı: } 3^2 - 3 - (2 + k) = " + L(sp.expand(9 - 3 - 2 - kp)) + r" \ne 0 \;\Rightarrow\; k \ne 4")
    basari("**Cevap:** $k > -\\dfrac{9}{4}$ ve $k \\ne 4$.")
    tablo = "| k | özdeğerler | durum |\n|:-:|:-:|:-:|\n"
    for kd in [sp.Integer(-3), sp.Rational(-9, 4), sp.Integer(0), sp.Integer(4), sp.Integer(6)]:
        kok = sp.roots(sp.Poly(p.subs(kp, kd), lam))
        liste = sorted(kok.items(), key=lambda x: (float(sp.re(sp.N(x[0]))), float(sp.im(sp.N(x[0])))))
        yazi = ",\\; ".join(f"{L(r)}" + (f"\\,(\\times{m})" if m > 1 else "") for r, m in liste)
        if any(not r.is_real for r in kok):
            durum = "karmaşık kök var ($k < -9/4$)"
        elif len(kok) < 3:
            durum = "katlı özdeğer (sınır durumu)"
        else:
            durum = "✅ 3 farklı reel özdeğer"
        tablo += f"| ${L(kd)}$ | ${yazi}$ | {durum} |\n"
    yaz("Birkaç k değeriyle kontrol:")
    yaz(tablo)

    baslik("Adım 3: k = 0 için köşegenleştirme")
    yaz("$k = 0$ koşulu sağlıyor (özdeğerler $-1, 2, 3$), o hâlde kesin köşegenleşir:")
    A0 = A.subs(kp, 0)
    formul("A = " + L(A0))
    onek("k = 0 · ")
    r = kosegenlestir(A0)
    ozet_goster(r)
    onek()

    baslik("Sınır durumu: k = 4 köşegenleşir mi?")
    A4 = A.subs(kp, 4)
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
