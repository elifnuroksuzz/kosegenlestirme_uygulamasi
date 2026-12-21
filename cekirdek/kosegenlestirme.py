"""Adım adım köşegenleştirme: karakteristik polinom, özdeğer, özvektör,
köşegenleşebilirlik, (simetrikse) Gram-Schmidt + birim vektör + Q, değilse P ve P⁻¹.
Tüm sağlamalar burada yapılır."""

from functools import reduce

import sympy as sp

from cekirdek.satir_indirgeme import satir_indirge
from cekirdek.sunum import basari, bilgi, hata, renkli, uyari
from cekirdek.yardimci import (
    L, baslik, birim_matris_yazi, formul, ic_carpim, k, kose, lam, norm, par, sade, sadeM,
    sagla, sifir_mi, t, tam_sayili, vmat, yaz,
)

def _ortak_carpan_bul(M):
    """Derste yapıldığı gibi (3x3): bir satır ya da sütun işlemiyle tüm elemanları (λ - r)
    çarpanını içeren bir satır/sütun oluşturur. En sade adayı döndürür, yoksa None."""
    adaylar = []
    for tur in ("R", "C"):
        X = M if tur == "R" else M.T
        for i in range(3):
            secenekler = [(None, 0)] + [(j, s) for j in range(3) if j != i for s in (1, -1)]
            for j, s in secenekler:
                yeni = X[i, :] if j is None else X[i, :] + s * X[j, :]
                yeni = yeni.applyfunc(sp.expand)
                if all(e == 0 for e in yeni):
                    continue
                g = reduce(sp.gcd, list(yeni))
                if sp.degree(g, lam) < 1:
                    continue
                g = sp.Poly(g, lam).monic().as_expr()
                kalan = (yeni / g).applyfunc(sp.cancel)
                if any(e.free_symbols for e in kalan):
                    continue
                if not any(abs(e) == 1 for e in kalan if e != 0):
                    continue
                puan = (sum(1 for e in kalan if e != 0), j is not None, tur == "C")
                adaylar.append((puan, tur, i, j, s, g, kalan))
    if not adaylar:
        return None
    return min(adaylar, key=lambda a: a[0])


def _ortak_carpan_goster(M):
    """Ortak çarpan yöntemiyle det(λI - A). Başarırsa True döner."""
    aday = _ortak_carpan_bul(M)
    if aday is None:
        return False
    _, tur, i, j, s, g, kalan = aday
    diger = "C" if tur == "R" else "R"
    X = M.copy() if tur == "R" else M.T.copy()
    yaz("Derste yapıldığı gibi: bir satır/sütun işlemiyle **ortak çarpan** oluşturup dışarı alıyoruz "
        "($\\det A = \\det A^T$ olduğu için sütun işlemi de serbest), sonra sıfır üretip o satıra göre açıyoruz.")
    goster = (lambda Y: Y) if tur == "R" else (lambda Y: Y.T)
    formul(r"\det(\lambda I - A) = " + vmat(M))
    if j is not None:
        X[i, :] = (X[i, :] + s * X[j, :]).applyfunc(sp.expand)
        isaret = "+" if s > 0 else "-"
        islem = f"{tur}_{{{i+1}}} \\to {tur}_{{{i+1}}} {isaret} {tur}_{{{j+1}}}"
        formul("= " + vmat(goster(X)) + r"\qquad" + renkli(r"(" + islem + r")", "islem"))
    X[i, :] = kalan
    gL = renkli(par(g), "ozdeger")
    formul("= " + gL + vmat(goster(X)) + r"\qquad(\text{ortak çarpan dışarı})")
    # sıfır üret: pivot olarak ±1 olan sütunu seç
    pv = next(c for c in range(3) if abs(kalan[c]) == 1)
    islemler = []
    for q in range(3):
        if q != pv and kalan[q] != 0:
            kat = kalan[q] / kalan[pv]
            X[:, q] = (X[:, q] - kat * X[:, pv]).applyfunc(sp.expand)
            isaret = "-" if kat > 0 else "+"
            k_yazi = "" if abs(kat) == 1 else L(abs(kat))
            islemler.append(f"{diger}_{{{q+1}}} \\to {diger}_{{{q+1}}} {isaret} {k_yazi}{diger}_{{{pv+1}}}")
    if islemler:
        formul("= " + gL + vmat(goster(X)) + r"\qquad" + renkli(r"(" + r",\; ".join(islemler) + r")", "islem"))
    # o satıra göre aç
    minor = X.minor_submatrix(i, pv)
    isaret_us = i + pv + 2
    if tur == "C":
        minor = minor.T
    yon = "satırına" if tur == "R" else "sütununa"
    yaz(f"Şimdi {i+1}. {yon} göre açıyoruz (o satırda tek sıfır olmayan eleman kaldı):")
    formul("= " + gL + f"\\cdot (-1)^{{{isaret_us}}}\\cdot {par(kalan[pv])}" + vmat(minor))
    md = sp.expand(minor.det() * (-1) ** isaret_us * kalan[pv])
    formul("= " + gL + par(md))
    sagla(sp.expand(g * md - M.det()) == 0, "Ortak çarpan yöntemiyle bulunan sonuç, determinantın doğrudan açılımıyla aynı.")
    return True


def karakteristik_goster(A):
    """det(λI - A) hesabını açık şekilde gösterir, polinomu döndürür."""
    n = A.rows
    M = lam * sp.eye(n) - A
    p = sp.expand(M.det())
    formul(r"\lambda I - A = " + L(M))
    if n == 3 and _ortak_carpan_goster(M):
        pass
    elif n == 3:
        p1, p2 = [], []
        for j in range(3):
            minor = M.minor_submatrix(0, j)
            md = sp.expand(minor.det())
            on = "" if j == 0 else ("- " if j % 2 else "+ ")
            p1.append(f"{on}{par(M[0, j])}{vmat(minor)}")
            p2.append(f"{on}{par(M[0, j])}{par(md)}")
        yaz("Birinci satıra göre kofaktör açılımı:")
        formul(r"\det(\lambda I - A) = " + vmat(M))
        formul("= " + " ".join(p1))
        formul("= " + " ".join(p2))
    elif n == 2:
        formul(r"\det(\lambda I - A) = " + vmat(M) + f" = {par(M[0,0])}{par(M[1,1])} - {par(M[0,1])}{par(M[1,0])}")
    formul("= " + L(p) + " = " + L(sp.factor(p)))
    return p


def ozdegerleri_bul(p, n):
    kokler = sp.roots(sp.Poly(p, lam))
    tamam = sum(kokler.values()) == n and all(
        r.is_real is True and not r.has(sp.I) and sp.count_ops(r) < 15 for r in kokler
    )
    return kokler, tamam


def ozvektor_goster(A, l, sayac):
    """λ için (λI - A)X = 0 sistemini satır indirgemeyle çözer, temel özvektörleri döndürür."""
    n = A.rows
    xs = sp.symbols(f"x1:{n+1}")
    M = sadeM(l * sp.eye(n) - A)
    baslik(f"Özvektör: λ = {sp.sstr(l)}")
    yaz(f"**$\\lambda = {L(l)}$ için** $(\\lambda I - A)X = 0$ sistemi:")
    formul(f"{par(l)}I - A = " + L(M))
    R, piv, adimlar = satir_indirge(M)
    for ops, Mi in adimlar:
        formul(r"\xrightarrow{\;" + renkli(r",\;\; ".join(ops), "islem") + r"\;}\;" + L(Mi))
    serbest = [j for j in range(n) if j not in piv]
    denk = []
    for i, pj in enumerate(piv):
        sag = -sum((R[i, f] * xs[f] for f in serbest), sp.Integer(0))
        denk.append(L(sp.Eq(xs[pj], sp.expand(sag))))
    if denk:
        formul(r",\qquad ".join(denk))
    yaz("Serbest değişken(ler): " + ", ".join(f"${L(xs[f])}$" for f in serbest)
        + f"  →  {len(serbest)} bağımsız özvektör.")
    temel = []
    for f in serbest:
        v = sp.zeros(n, 1)
        v[f] = 1
        for i, pj in enumerate(piv):
            v[pj] = -R[i, f]
        temel.append(sadeM(v))
    genel = sum((xs[f] * v for f, v in zip(serbest, temel)), sp.zeros(n, 1))
    formul("X = " + L(sp.Matrix(xs)) + " = " + L(genel) + " = "
           + " + ".join(f"{L(xs[f])}{L(v)}" for f, v in zip(serbest, temel)))
    sonuc = []
    for v in temel:
        w, c = tam_sayili(v)
        isim = f"P_{{{sayac + len(sonuc)}}}"
        if c != 1:
            formul(f"{isim} = {L(c)}\\cdot{L(v)} = " + renkli(L(w), "vektor") +
                   r"\qquad(\text{kesirden kurtulmak için; özvektörün katı yine özvektördür})")
        else:
            formul(renkli(f"{isim} = {L(w)}", "vektor"))
        Av = sadeM(A * w)
        sagla(sifir_mi(Av - l * w),
              f"$A{isim} = {L(Av)} = {L(l)}\\cdot{L(w)} = \\lambda {isim}$")
        sonuc.append(w)
    return sonuc


def gram_schmidt_goster(vektorler, isimler):
    """Gram-Schmidt adımlarını sayılarla yazar. isimler: [1, 2, ...] (P ve Q indeksleri)."""
    Q = []
    for a, (v, i) in enumerate(zip(vektorler, isimler)):
        if a == 0:
            formul(f"Q_{{{i}}} = P_{{{i}}} = {L(v)}")
            Q.append(v)
            continue
        sembol = [f"P_{{{i}}}"]
        sayi = [L(v)]
        sonuc = sp.Matrix(v)
        for q, j in zip(Q, isimler[:a]):
            d1, _ = ic_carpim(v, q)
            d2, _ = ic_carpim(q, q)
            sembol.append(f"- \\frac{{\\langle P_{{{i}}}, Q_{{{j}}}\\rangle}}{{\\langle Q_{{{j}}}, Q_{{{j}}}\\rangle}} Q_{{{j}}}")
            sayi.append(f"- \\frac{{{L(d1)}}}{{{L(d2)}}}{L(q)}")
            sonuc = sonuc - (d1 / d2) * q
        sonuc = sadeM(sonuc)
        formul(f"Q_{{{i}}} = " + " ".join(sembol))
        formul("= " + " ".join(sayi) + " = " + L(sonuc))
        w, c = tam_sayili(sonuc)
        if c != 1:
            formul(f"Q_{{{i}}} \\to {L(c)}\\cdot Q_{{{i}}} = {L(w)}"
                   r"\qquad(\text{yön aynı; zaten birim yapılacak})")
        Q.append(w)
    return Q


def normalize_goster(Q, isimler):
    U, normlar = [], []
    for q, i in zip(Q, isimler):
        nr, ic = norm(q)
        u = sadeM(q / nr)
        formul(f"\\|Q_{{{i}}}\\| = \\sqrt{{{ic}}} = {L(nr)}"
               f"\\quad\\Rightarrow\\quad u_{{{i}}} = \\frac{{Q_{{{i}}}}}{{\\|Q_{{{i}}}\\|}} = "
               f"\\frac{{1}}{{{L(nr)}}}{L(q)} = {birim_matris_yazi([q], [nr])}")
        U.append(u)
        normlar.append(nr)
    return U, normlar


def kosegenlestir(A, ad="A"):
    """Bir matrisi adım adım köşegenleştirir, tüm sağlamaları yapar.
    Dönüş: sözlük (kosegen, simetrik, ozd, P, Pinv, D, Pint, Pint_inv) ya da None."""
    A = sp.Matrix(A)
    n = A.rows
    simetrik = A == A.T

    baslik("Adım 1: Karakteristik polinom")
    p = karakteristik_goster(A)

    baslik("Adım 2: Özdeğerler ve iz / determinant sağlaması")
    kokler, tamam = ozdegerleri_bul(p, n)
    if not tamam:
        yaklasik = [sp.N(r, 6) for r in sp.Poly(p, lam).nroots()]
        uyari("Bu matrisin özdeğerleri reel ve kapalı (tam) formda değil, adım adım çözüm "
                   "gösterilemiyor. Sayısal değerler: " + ", ".join(f"${L(r)}$" for r in yaklasik))
        return None
    sirali = sorted(kokler, key=lambda r: float(sp.N(r)))
    ozd = [r for r in sirali for _ in range(kokler[r])]
    formul(r"\det(\lambda I - A) = 0 \;\Rightarrow\; "
           + renkli(r",\;\; ".join(f"\\lambda_{{{i+1}}} = {L(l)}" for i, l in enumerate(ozd)), "ozdeger"))
    iz = A.trace()
    iz_yazi = " + ".join(par(A[i, i]) for i in range(n))
    sagla(sade(iz - sum(ozd)) == 0,
          f"$\\mathrm{{iz}}(A) = {iz_yazi} = {L(iz)}$ ve "
          f"$\\lambda_1 + \\dots + \\lambda_{n} = {' + '.join(par(l) for l in ozd)} = {L(sade(sum(ozd)))}$  "
          "(köşegen toplamı = özdeğerler toplamı)")
    detA = A.det()
    carpim = sade(sp.Mul(*ozd))
    sagla(sade(detA - carpim) == 0,
          f"$\\det A = {L(detA)}$ ve $\\lambda_1 \\cdots \\lambda_{n} = "
          f"{' '.join(par(l) for l in ozd)} = {L(carpim)}$  (determinant = özdeğerler çarpımı)")
    if detA == 0:
        bilgi("0 bir özdeğer → $\\det A = 0$ → A tersinir **değil**.")

    vektorler, gruplar, gtablo = [], {}, []
    for l in sirali:
        temel = ozvektor_goster(A, l, len(vektorler) + 1)
        gruplar[l] = list(range(len(vektorler), len(vektorler) + len(temel)))
        vektorler += temel
        gtablo.append((l, kokler[l], len(temel)))

    baslik("Adım 4: Köşegenleştirilebilir mi?")
    tablo = "| Özdeğer | Cebirsel katlılık (kök kaç kez) | Geometrik katlılık (bağımsız özvektör) |\n|:-:|:-:|:-:|\n"
    tablo += "\n".join(f"| ${L(l)}$ | {c} | {g} |" for l, c, g in gtablo)
    yaz(tablo)
    if len(vektorler) < n:
        bozuk = [f"$\\lambda = {L(l)}$" for l, c, g in gtablo if g < c]
        hata(f"{', '.join(bozuk)} için geometrik katlılık < cebirsel katlılık. Toplam yalnızca "
                 f"{len(vektorler)} bağımsız özvektör var, {n}x{n} tersinir bir P kurulamaz. "
                 f"**{ad} köşegenleştirilemez.**")
        return dict(kosegen=False, simetrik=simetrik, ozd=ozd)
    basari(f"Her özdeğer için geometrik = cebirsel katlılık → {n} bağımsız özvektör var → "
               f"**{ad} köşegenleştirilebilir.**")

    D = kose(ozd)
    Pint = sp.Matrix.hstack(*vektorler)
    isimler = list(range(1, n + 1))

    if simetrik:
        baslik("Adım 5: Özvektörlerin iç çarpımları (diklik kontrolü)")
        yaz("Matris **simetrik** ($A = A^T$). Teorem 6.2.1: farklı özdeğerlere ait özvektörler kendiliğinden diktir. "
            "Aynı özdeğerden gelen özvektörler ise dik olmak zorunda değildir.")
        gs_gerek = False
        for i in range(n):
            for j in range(i + 1, n):
                d, yazi = ic_carpim(vektorler[i], vektorler[j])
                ifade = f"$\\langle P_{i+1}, P_{j+1}\\rangle = {yazi} = {L(d)}$"
                if ozd[i] != ozd[j]:
                    sagla(d == 0, ifade + f"  (farklı özdeğerler ${L(ozd[i])} \\ne {L(ozd[j])}$ → dik)")
                elif d == 0:
                    bilgi(ifade + "  (aynı özdeğer ama zaten dik)")
                else:
                    gs_gerek = True
                    uyari(ifade + f"  ≠ 0 → aynı özdeğer (${L(ozd[i])}$), dik **değil**. Gram-Schmidt gerekli.")

        baslik("Adım 6: Gram-Schmidt ile dikleştirme")
        Q = list(vektorler)
        if not gs_gerek:
            yaz("Tüm özvektörler zaten birbirine dik, Gram-Schmidt gerekmiyor: $Q_i = P_i$.")
        else:
            yaz("Formül: $Q_1 = P_1$, $\\;Q_2 = P_2 - \\dfrac{\\langle P_2, Q_1\\rangle}{\\langle Q_1, Q_1\\rangle}Q_1$, "
                "$\\;Q_3 = P_3 - \\dfrac{\\langle P_3, Q_1\\rangle}{\\langle Q_1, Q_1\\rangle}Q_1 - "
                "\\dfrac{\\langle P_3, Q_2\\rangle}{\\langle Q_2, Q_2\\rangle}Q_2$. "
                "Sadece aynı özdeğerin özvektörlerine uygulamak yeterli (diğerleri zaten dik).")
            for l, idx in gruplar.items():
                if len(idx) > 1:
                    yaz(f"$\\lambda = {L(l)}$ özvektörleri için:")
                    yeni = gram_schmidt_goster([vektorler[i] for i in idx], [i + 1 for i in idx])
                    for i, q in zip(idx, yeni):
                        Q[i] = q
        tum_dik = True
        satirlar = []
        for i in range(n):
            for j in range(i + 1, n):
                d, yazi = ic_carpim(Q[i], Q[j])
                tum_dik &= d == 0
                satirlar.append(f"\\langle Q_{{{i+1}}}, Q_{{{j+1}}}\\rangle = {yazi} = {L(d)}")
        for s in satirlar:
            formul(s)
        sagla(tum_dik, "Tüm $Q_i$ vektörleri birbirine dik (iç çarpımları 0).")

        baslik("Adım 7: Birim vektör yapma (normalizasyon) ve Q matrisi")
        U, normlar = normalize_goster(Q, isimler)
        Qm = sp.Matrix.hstack(*U)
        Q_yazi = birim_matris_yazi(Q, normlar)
        formul("Q = [u_1\\; u_2\\; \\cdots] = " + renkli(Q_yazi, "sonuc"))
        QtQ = sadeM(Qm.T * Qm)
        formul("Q^T Q = " + L(QtQ))
        sagla(QtQ == sp.eye(n), "$Q^TQ = I$ → Q ortogonal, yani $Q^{-1} = Q^T$ (ters almaya gerek yok).")
        QtAQ = sadeM(Qm.T * A * Qm)
        formul("Q^T A\\, Q = " + renkli(L(QtAQ), "sonuc") + " = D")
        sagla(QtAQ == D, "$Q^TAQ = D$; köşegende özdeğerler, Q'nun sütun sırasıyla aynı sırada.")
        Pint = sp.Matrix.hstack(*Q)
        sonuc = dict(kosegen=True, simetrik=True, ozd=ozd, P=Qm, Pinv=Qm.T, D=D,
                     Pint=Pint, Pint_inv=Pint.inv(), Q_yazi=Q_yazi)
    else:
        baslik("Adım 5: P matrisi ve P⁻¹AP = D")
        yaz("Matris simetrik **değil**, bu yüzden özvektörlerin dik olması gerekmez ve $P^{-1}$ gerçekten hesaplanmalıdır "
            "($Q^T$ kısayolu yok).")
        ornek = [(i, j) for i in range(n) for j in range(i + 1, n) if ic_carpim(vektorler[i], vektorler[j])[0] != 0]
        if ornek:
            i, j = ornek[0]
            d, yazi = ic_carpim(vektorler[i], vektorler[j])
            bilgi(f"Örnek: $\\langle P_{i+1}, P_{j+1}\\rangle = {yazi} = {L(d)} \\ne 0$ → simetrik olmayan matriste "
                    "özvektörler dik değil.")
        detP = Pint.det()
        formul("P = [P_1\\; P_2\\; \\cdots] = " + renkli(L(Pint), "vektor") + f",\\qquad \\det P = {L(detP)}")
        sagla(detP != 0, "$\\det P \\ne 0$ → sütunlar lineer bağımsız, P tersinir.")
        Pinv = Pint.inv()
        formul("P^{-1} = " + L(Pinv))
        sagla(sadeM(Pint * Pinv) == sp.eye(n), "$P P^{-1} = I$.")
        PAP = sadeM(Pinv * A * Pint)
        formul("P^{-1}AP = " + renkli(L(PAP), "sonuc") + " = D")
        sagla(PAP == D, "$P^{-1}AP = D$; köşegende özdeğerler, P'nin sütun sırasıyla aynı sırada.")
        sagla(sadeM(A * Pint - Pint * D) == sp.zeros(n), "$AP = PD$ (her sütun için $AP_i = \\lambda_i P_i$).")
        sonuc = dict(kosegen=True, simetrik=False, ozd=ozd, P=Pint, Pinv=Pinv, D=D,
                     Pint=Pint, Pint_inv=Pinv)
    return sonuc


def ozet_goster(r):
    """Son gösterim: P/Q, D, Aᵏ ve e^{At} yazımı."""
    baslik("Özet: köşegen form, kuvvet ve üstel")
    P, D = r["P"], r["D"]
    ad, adinv = ("Q", "Q^T") if r["simetrik"] else ("P", "P^{-1}")
    Dk = kose([l ** k for l in r["ozd"]])
    eDt = kose([sp.exp(l * t) for l in r["ozd"]])
    formul(f"{ad} = {r.get('Q_yazi') or L(P)},\\qquad D = {L(D)}")
    formul(f"{adinv}\\,A\\,{ad} = D \\quad\\Longleftrightarrow\\quad A = {ad}\\,D\\,{adinv}")
    formul(f"A^k = {ad}\\,D^k\\,{adinv},\\qquad D^k = {L(Dk)}")
    formul(f"e^{{At}} = {ad}\\,e^{{Dt}}\\,{adinv},\\qquad e^{{Dt}} = {L(eDt)}")
    if all(l.is_rational for l in r["ozd"]):
        eAt = (r["Pint"] * eDt * r["Pint_inv"]).applyfunc(sp.expand)
        formul("e^{At} = " + L(eAt))
        sagla(sifir_mi(eAt.subs(t, 0) - sp.eye(D.rows)), "$e^{A\\cdot 0} = I$.")
        return eAt
    return None
