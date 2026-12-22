"""KÖŞEGENLEŞTİRME ALGORİTMASI (adım adım, tüm sağlamalarla).

Ana fonksiyon: kosegenlestir(A). Sırasıyla:
  Adım 1  Karakteristik polinom      det(λI - A)        → karakteristik_goster (satır işlemleri, (λ - r) dışarı)
  Adım 2  Özdeğerler                 polinomun kökleri  → ozdegerleri_bul
          Sağlama: iz(A) = Σλ,  det(A) = Πλ
  Adım 3  Özvektörler                (λI - A)X = 0      → ozvektor_goster  (Gauss-Jordan)
          Sağlama: AP = λP
  Adım 4  Köşegenleşir mi?           geometrik = cebirsel katlılık mı?
  Adım 5+ Simetrikse:   iç çarpımlar → Gram-Schmidt → birim vektör → Q,  QᵀQ = I,  QᵀAQ = D
          Değilse:      P = [P₁ P₂ ...],  det P ≠ 0,  P⁻¹ (Gauss-Jordan),  P⁻¹AP = D
Sonda: ozet_goster → Aᵏ = PDᵏP⁻¹, e^(At) = Pe^(Dt)P⁻¹ ve A⁻¹ = PD⁻¹P⁻¹

Hesapların hepsi kendi yazdığımız Matris / Polinom / Kok sınıflarıyla yapılır.
"""

from fractions import Fraction

from cekirdek.latex import (
    carpanli_yazi, dogrusal_yazi, ikinci_derece_kok_yazi, kuvvet_yazi, polinom_yazi, ustel_yazi,
)
from cekirdek.matris import Matris, ic_carpim_degeri
from cekirdek.polinom import Polinom, bol, ikinci_derece_kokler, rasyonel_kokler, sayisal_kokler
from cekirdek.satir_indirgeme import satir_indirge, sifir_uzayi, ters
from cekirdek.sunum import basari, bilgi, hata, renkli, uyari
from cekirdek.ustel import UstelToplam
from cekirdek.sayilar import ekok_listesi
from cekirdek.yardimci import (
    L, baslik, birim_matris_yazi, formul, ic_carpim, kose, lam, norm, par, sagla, tam_sayili, vmat, yaz,
)


# =============================================================================
# ADIM 1: KARAKTERİSTİK POLİNOM  det(λI - A)
#   Açılım yok, λ³ yok:
#     1) λ = r koyunca matris tekilse sütunlar arasında bağıntı vardır (ör. C₁ + C₃ = 0).
#        Aynı sütun işlemini λ'lı matriste yap → o sütunun her elemanı (λ - r)'nin katı olur.
#     2) (λ - r)'yi sütundan dışarı al.
#     3) Satır işlemiyle ilk sütunu (1, 0, 0) yap.
#     4) 1. sütuna göre aç → tek minör kalır. 2x2 kalınca ad - bc ile bitir.
# =============================================================================

# Ne işe yarar: λI − A matrisini kurar: köşegende λ − aᵢᵢ, diğer elemanların işareti değişir.
def karakteristik_matris(A):
    """λI - A : köşegende (λ - aᵢᵢ), diğer yerlerde -aᵢⱼ. Elemanlar polinomdur."""
    n = A.satir_sayisi
    return Matris([[(lam if i == j else Polinom([0])) - A[i, j] for j in range(n)] for i in range(n)])


# Ne işe yarar: Özdeğer olabilecek sayıları bulur: det A'nın bölenleri (rasyonel kök teoremi).
def ozdeger_adaylari(A):
    """Özdeğer adayları (polinomu açmadan, rasyonel kök teoremi):
    dA tam sayılı olsun (d = paydaların ekok'u). Kökler k/d biçimindedir;
    k, det(dA)'yı böler ve |k| ≤ en büyük satır toplamı."""
    n = A.satir_sayisi
    d = ekok_listesi(Fraction(A[i, j]).denominator for i in range(n) for j in range(n))
    B = A * d
    sinir = int(max(sum(abs(B[i, j]) for j in range(n)) for i in range(n)))
    D = B.det()
    adaylar = []
    for k in sorted(range(-sinir, sinir + 1), key=lambda k: (abs(k), -k)):   # 0, 1, -1, 2, -2, ...
        if D == 0 or (k != 0 and D % k == 0):
            adaylar.append(Fraction(k, d))
    return adaylar


# Ne işe yarar: Bir elemanda λ yerine bir sayı koyar.
def _deger(x, r):
    """Elemanın λ = r'deki değeri."""
    return x.deger(r) if isinstance(x, Polinom) else x


# Ne işe yarar: (λ − r)'nin katı olan bir elemandan (λ − r)'yi dışarı alır, kalan sayıyı verir.
def _cikar(x, r):
    """x = (λ - r)·c ise c sayısını döndürür."""
    return bol(Polinom.yap(x), Polinom([-r, 1]))[0].k[0]


# Ne işe yarar: Determinantın asıl hesabı: sütun işlemiyle (λ − r)'yi dışarı alır, 1. sütunu (1, 0, 0) yapar, minöre geçer.
def carpan_ayirarak_indir(M, adaylar):
    """Sütun işlemiyle (λ - r)'yi dışarı alır, satır işlemiyle 1. sütunu (1, 0, ..., 0) yapar,
    minöre geçer. 2x2 minör kalınca durur (onun determinantı ad - bc)."""
    U = M.kopya()
    n = U.satir_sayisi
    adimlar, carpanlar, isaret = [], [], 1

    def kaydet(islem):
        adimlar.append((islem, U.kopya(), list(carpanlar), isaret, s))

    s = 0                                                 # minörün ilk satırı/sütunu
    while n - s > 2:
        blok = range(s, n)
        deger_al = lambda r: Matris([[_deger(U[i, j], r) for j in blok] for i in blok])

        # 1) λ = r koyunca minör tekil mi?  (det = 0 ise r bir özdeğer)
        r = next((a for a in adaylar if deger_al(a).det() == 0), None)
        if r is None:                                     # rasyonel kök kalmadı
            break
        Mr = deger_al(r)

        # 2) sütun bağıntısı:  Mr·x = 0  (Gauss-Jordan), tam sayılı yapılır
        R, piv, _ = satir_indirge(Mr)
        secenekler = []
        for v in sifir_uzayi(R, piv)[0]:
            x = tam_sayili(v)[0]
            x = {s + i: x[i, 0] for i in range(len(blok)) if x[i, 0] != 0}
            for k in x:                                   # Cₖ değişecek sütun
                w = [0] * n
                for i, xi in x.items():
                    w = [a + Fraction(xi, x[k]) * b for a, b in zip(w, U.sutun_al(i))]
                w = [_cikar(e, r) for e in w]
                bir_var = any(abs(w[i]) == 1 for i in blok)
                puan = (k != s, not bir_var, abs(x[k]) != 1, len(x), k)
                secenekler.append((puan, x, k))
        _, x, k = min(secenekler, key=lambda t: t[0])
        if x[k] < 0:
            x = {i: -xi for i, xi in x.items()}
        kaydet(("bagint", r, Mr, x, k))

        # 3) Cₖ → Cₖ + (xᵢ/xₖ)·Cᵢ
        for i, xi in x.items():
            if i != k:
                c = Fraction(xi, x[k])
                U.sutun_koy(k, [a + c * b for a, b in zip(U.sutun_al(k), U.sutun_al(i))])
                kaydet(("sutun_ekle", k, i, c))

        # 4) Cₖ'nin her elemanı (λ - r)'nin katı → dışarı al
        U.sutun_koy(k, [_cikar(e, r) for e in U.sutun_al(k)])
        carpanlar.append(r)
        kaydet(("sutun_cikar", k, r))

        # 5) bu sütunu minörün 1. sütunu yap; pivotu (önce ±1) en üste al  (değiştirme → işaret değişir)
        if k != s:
            for i in range(n):
                U[i, s], U[i, k] = U[i, k], U[i, s]
            isaret = -isaret
            kaydet(("sutun_degistir", s, k))
        p = min((i for i in blok if U[i, s] != 0), key=lambda i: (abs(U[i, s]) != 1, i != s, i))
        if p != s:
            U.satir_degistir(s, p)
            isaret = -isaret
            kaydet(("degistir", s, p))

        # 6) 1. sütunun altını satır işlemiyle sıfırla:  Rᵢ → Rᵢ - (aᵢ/pivot)·Rₛ
        pivot = U[s, s]
        for i in range(s + 1, n):
            if U[i, s] != 0:
                c = -U[i, s] / pivot
                U.satir_koy(i, [e + c * b for e, b in zip(U.satir_al(i), U.satir_al(s))])
                kaydet(("ekle", i, s, c))

        # 7) 1. sütun (pivot, 0, ..., 0) → 1. sütuna göre aç, minöre geç
        kaydet(("minor", s, pivot))
        s += 1
    return dict(adimlar=adimlar, carpanlar=carpanlar, isaret=isaret, U=U, s=s)


# Ne işe yarar: En sonda kalan küçük minörü (2x2) verir.
def _kalan_blok(sonuc):
    U, s, n = sonuc["U"], sonuc["s"], sonuc["U"].satir_sayisi
    return Matris([[U[i, j] for j in range(s, n)] for i in range(s, n)])


# Ne işe yarar: Dışarı alınan çarpanları ve kalan minörü çarpıp karakteristik polinomu verir.
def ayrisimdan_polinom(sonuc):
    """det = işaret · Π(λ - r) · pivotlar · det(kalan minör)  →  polinom."""
    p = Polinom([sonuc["isaret"]])
    for r in sonuc["carpanlar"]:
        p = p * Polinom([-r, 1])
    for i in range(sonuc["s"]):
        p = p * sonuc["U"][i, i]
    if sonuc["s"] < sonuc["U"].satir_sayisi:
        p = p * _kalan_blok(sonuc).det()
    return Polinom.yap(p)


# Ne işe yarar: det(λI − A)'yı hesaplar (ekrana yazmadan).
def karakteristik_polinom(A):
    M = karakteristik_matris(A)
    return ayrisimdan_polinom(carpan_ayirarak_indir(M, ozdeger_adaylari(A)))


# ---- ekrana yazma ----

# Ne işe yarar: Ekran için: R₁, C₂ gibi satır/sütun adı yazar.
def _satir_adi(i, harf="R"):
    return f"{harf}_{{{i+1}}}"


# Ne işe yarar: Ekran için: bir satır/sütun işlemini yazıya çevirir (R₃ → R₃ − R₁ gibi).
def islem_yazi(islem):
    """Bir satır/sütun işlemini yazıya çevirir."""
    tur = islem[0]
    if tur == "degistir":
        return f"R_{{{islem[1]+1}}} \\leftrightarrow R_{{{islem[2]+1}}}"
    if tur == "sutun_degistir":
        return f"C_{{{islem[1]+1}}} \\leftrightarrow C_{{{islem[2]+1}}}"
    if tur == "sutun_cikar":
        _, i, r = islem
        return f"C_{{{i+1}}}\\text{{'den }}{par(lam - r)}\\text{{ dışarı}}"
    harf = "C" if tur == "sutun_ekle" else "R"
    _, i, j, k = islem
    if isinstance(k, Polinom) and not k.sabit_mi():
        return f"{harf}_{{{i+1}}} \\to {harf}_{{{i+1}}} + {par(k)}{harf}_{{{j+1}}}"
    k = k.k[0] if isinstance(k, Polinom) else k
    isaret = "-" if k < 0 else "+"
    kat = "" if abs(k) == 1 else L(abs(k))
    return f"{harf}_{{{i+1}}} \\to {harf}_{{{i+1}}} {isaret} {kat}{harf}_{{{j+1}}}"


# Ne işe yarar: Ekran için: sütun bağıntısını yazar (C₁ + C₃ = 0 gibi).
def _bagint_yazi(y, harf="C"):
    """{0: 1, 2: 1} → C_1 + C_3"""
    parca = []
    for i, yi in sorted(y.items()):
        kat = "" if abs(yi) == 1 else str(abs(yi))
        if not parca:
            parca.append(("-" if yi < 0 else "") + f"{kat}{harf}_{{{i+1}}}")
        else:
            parca.append(f" {'-' if yi < 0 else '+'} {kat}{harf}_{{{i+1}}}")
    return "".join(parca)


# Ne işe yarar: Ekran için: determinantın önünde biriken çarpanları yazar ((λ − 1) gibi).
def _onek(carpanlar, isaret, sabit=1):
    """Determinantın önünde biriken çarpanlar: işaret · sabit · (λ - r)..."""
    sabit = sabit * isaret
    yazi = "".join(par(lam - r) for r in carpanlar)
    if sabit == 1:
        return yazi
    if sabit == -1:
        return "-" + yazi
    return L(sabit) + (r"\," + yazi if yazi else r"\cdot ")


# Ne işe yarar: Üzerinde çalışılan minörü (alt matrisi) verir.
def _blok(M, s):
    """M'nin s. satır/sütundan başlayan alt matrisi (o anda üzerinde çalışılan minör)."""
    n = M.satir_sayisi
    return Matris([[M[i, j] for j in range(s, n)] for i in range(s, n)])


# Ne işe yarar: Ekran için: minörü |…| ile yazar (1x1 ise parantezle).
def _goster(B):
    """1x1 minör |a| mutlak değerle karışmasın diye (a) diye yazılır."""
    return par(B[0, 0]) if B.satir_sayisi == 1 else vmat(B)


# Ne işe yarar: Ekran için: satır numaralarını minörün kendi numaralarına çevirir.
def _kaydir(islem, s):
    """Satır/sütun numaralarını minörün kendi numaralarına çevirir (R₂ → R₁ gibi)."""
    tur = islem[0]
    if tur in ("degistir", "sutun_degistir"):
        return (tur, islem[1] - s, islem[2] - s)
    if tur == "sutun_cikar":
        return (tur, islem[1] - s, islem[2])
    return (tur, islem[1] - s, islem[2] - s, islem[3])


# Ne işe yarar: Determinant hesabını adım adım ekrana yazar (Neden λ = 1?, işlemler, minör, ad − bc).
def ayrisim_goster(M, adaylar, ad=r"\lambda I - A"):
    """Determinantı adım adım yazar. Dönüş: (kökler {r: kaç kez}, kalan polinom)."""
    sonuc = carpan_ayirarak_indir(M, adaylar)
    n = M.satir_sayisi
    denenen = set()
    formul(f"\\det({ad}) = " + vmat(M))
    for islem, Mi, carp, isaret, s in sonuc["adimlar"]:
        sabit = Fraction(1)
        for i in range(s):
            sabit *= Mi[i, i]
        if islem[0] == "bagint":
            _, r, Mr, x, k = islem
            carpan = f"$(\\lambda {'-' if r >= 0 else '+'} {L(abs(r))})$"
            if r not in denenen:
                yaz(f"**Neden λ = {L(r)}?** {L(r)}, özdeğer adaylarından biri (det A'nın böleni). λ yerine {L(r)} koyunca "
                    f"determinant 0 çıkıyor, yani sütunlar arasında bir bağıntı var. Aynı sütun işlemini λ'lı matriste "
                    f"yapınca ${_satir_adi(k - s, 'C')}$ sütununun her elemanı λ = {L(r)}'de 0 olur, "
                    f"yani hepsi {carpan}'in katıdır → {carpan}'i dışarı alırız.")
            else:
                yaz(f"**λ = {L(r)} yine deneniyor** (kök birden fazla kez olabilir): minör yine tekil "
                    f"→ bir {carpan} daha dışarı çıkacak.")
            denenen.add(r)
            formul(f"\\lambda = {L(r)}:\\;" + L(Mr) + r"\qquad "
                   + renkli(_bagint_yazi({i - s: v for i, v in x.items()}) + " = 0", "islem"))
            continue
        if islem[0] == "minor":
            _, s0, pivot = islem
            yaz(f"1. sütun ({L(pivot)}, 0, …, 0) oldu → **1. sütuna göre minör aç**: 0'ların terimleri gider, "
                f"sadece {L(pivot)}'in minörü kalır ({L(pivot)}'in satırını ve sütununu kapat, işaret +).")
            formul(r"\xrightarrow{\;" + renkli(r"\text{1. sütuna göre aç}", "islem") + r"\;}\;"
                   + _onek(carp, isaret, sabit) + r"\cdot " + par(pivot) + r"\cdot " + _goster(_blok(Mi, s0 + 1)))
            continue
        formul(r"\xrightarrow{\;" + renkli(islem_yazi(_kaydir(islem, s)), "islem") + r"\;}\;"
               + _onek(carp, isaret, sabit) + vmat(_blok(Mi, s)))

    # kalan minör (2x2 → ad - bc)
    U, s = sonuc["U"], sonuc["s"]
    sabit = Fraction(sonuc["isaret"])
    for i in range(s):
        sabit *= U[i, i]
    B = _kalan_blok(sonuc)
    onek = _onek(sonuc["carpanlar"], 1, sabit)
    kalan = Polinom.yap(B.det())
    if B.satir_sayisi == 2:
        a, b, c, d = B[0, 0], B[0, 1], B[1, 0], B[1, 1]
        yaz("Kalan 2×2 determinantı hesaplıyoruz: $ad - bc$.")
        ad_, bc_ = Polinom.yap(a * d), Polinom.yap(b * c)
        orta = polinom_yazi(ad_) + (f" {'+' if bc_.k[0] < 0 else '-'} {L(abs(bc_.k[0]))}" if bc_.sabit_mi()
                                    else " - " + par(bc_))
        def _carp(x, y):
            return par(x) + ("" if par(x).endswith(r"\right)") and par(y).startswith(r"\left(") else r"\cdot ") + par(y)
        formul(onek + r"\left[" + _carp(a, d) + " - " + _carp(b, c) + r"\right] = "
               + onek + r"\left[" + orta + r"\right] = " + onek + par(kalan))
    elif B.satir_sayisi > 2:
        yaz("Bu minörde rasyonel kök yok; determinantı doğrudan alınır (kökleri √ ya da karmaşık).")
    kokler = {}
    for r in sonuc["carpanlar"]:
        kokler[r] = kokler.get(r, 0) + 1
    kalan_kok, kalan_son = carpanlari(kalan) if kalan.derece() >= 1 else ({}, kalan)
    for r, m in kalan_kok.items():
        kokler[r] = kokler.get(r, 0) + m
    if kalan_kok and kalan.derece() >= 2:
        formul(par(kalan) + " = " + carpanli_yazi(kalan_kok, kalan_son))
    formul(f"\\det({ad}) = " + onek + (r"\," if onek not in ("", "-") else "")
           + carpanli_yazi(kalan_kok, kalan_son) + " = " + renkli(carpanli_yazi(kokler, kalan_son * sabit), "sonuc"))
    return kokler, kalan_son * sabit


# Ne işe yarar: Adım 1'i ekrana yazar: λI − A, adaylar, determinant, sağlama.
def karakteristik_goster(A):
    """det(λI - A) hesabını açık şekilde gösterir, polinomu döndürür (polinom ekrana açılmaz)."""
    n = A.satir_sayisi
    M = karakteristik_matris(A)
    birim_l = Matris([[lam if i == j else Polinom([0]) for j in range(n)] for i in range(n)])
    yaz("$\\lambda I - A$: köşegende $\\lambda - a_{ii}$, diğer bütün elemanların **işareti değişir** ($-a_{ij}$).")
    formul(r"\lambda I - A = " + L(birim_l) + " - " + L(A) + " = " + L(M))
    adaylar = ozdeger_adaylari(A)
    yaz("**Özdeğer adayları** (rasyonel kök teoremi): $\\det A$'nın bölenleri → "
        + ", ".join(f"${L(a)}$" for a in adaylar[:12]) + (" …" if len(adaylar) > 12 else "")
        + ". Her adayı λ yerine koyup matris tekil mi diye bakıyoruz.")
    kokler, kalan = ayrisim_goster(M, adaylar)
    p = Polinom([1])
    for r, m in kokler.items():
        p = p * Polinom([-r, 1]) ** m
    p = p * kalan
    sagla(p.deger(0) == (-1) ** n * A.det(),
          f"$\\lambda = 0$ koyunca: $\\Delta(0) = {L(p.deger(0))}$ ve $(-1)^{{{n}}}\\det A = {L((-1) ** n * A.det())}$.")
    return p


# =============================================================================
# ADIM 2: ÖZDEĞERLER (karakteristik polinomun kökleri)
# =============================================================================

# Ne işe yarar: Polinomu çarpanlarına ayırır: kökleri ve kaç kez olduklarını verir.
def carpanlari(p):
    """p = (λ - r₁)^m₁ ... · kalan  biçimi için (kökler, kalan) döndürür."""
    kokler, _ = rasyonel_kokler(p)
    urun = Polinom([1])
    for r, m in kokler.items():
        urun = urun * Polinom([-r, 1]) ** m
    return kokler, bol(p, urun)[0]


# Ne işe yarar: Özdeğerleri bulur, hepsi rasyonel mi diye bakar.
def ozdegerleri_bul(p, n):
    """Rasyonel kök teoremiyle kökleri bulur. tamam = n kökün hepsi rasyonel mi?"""
    kokler, kalan = carpanlari(p)
    return kokler, sum(kokler.values()) == n, kalan


# Ne işe yarar: Özdeğer sağlaması: toplam = köşegen toplamı, çarpım = det A.
def ozdeger_sagla(A, ozd):
    """Özdeğer sağlaması:  1) toplam = köşegen toplamı (iz),  2) çarpım = det A."""
    n = A.satir_sayisi
    ozd = sorted(ozd, reverse=True)
    toplam, carpim = sum(ozd), Fraction(1)
    for l in ozd:
        carpim *= l
    iz, detA = A.iz(), A.det()
    t1, t2 = toplam == iz, carpim == detA
    yaz("**1) Toplam = köşegen toplamı**\n"
        f"- Özdeğerler: ${' + '.join(par(l) for l in ozd)} = {L(toplam)}$\n"
        f"- Köşegen: ${' + '.join(par(A[i, i]) for i in range(n))} = {L(iz)}$ {'✅' if t1 else '❌'}\n\n"
        "**2) Çarpım = det A**\n"
        f"- Özdeğerler: ${r' \cdot '.join(par(l) for l in ozd)} = {L(carpim)}$\n"
        f"- $\\det A = {L(detA)}$ {'✅' if t2 else '❌'}")
    return t1 and t2


# Ne işe yarar: √'li ya da karmaşık kökleri yazıya çevirir.
def _kapali_olmayan_kokler(kalan):
    """Rasyonel olmayan kökleri yazı olarak verir (2. derece ise tam, değilse yaklaşık)."""
    if kalan.derece() == 2:
        return [ikinci_derece_kok_yazi(*k) for k in ikinci_derece_kokler(kalan)]
    return [f"{z.real:.6g}" + (f" {'+' if z.imag >= 0 else '-'} {abs(z.imag):.6g}i" if abs(z.imag) > 1e-9 else "")
            for z in sayisal_kokler(kalan)]


# =============================================================================
# ADIM 3: ÖZVEKTÖRLER  (λI - A)X = 0
# =============================================================================

# Ne işe yarar: Bir özdeğer için özvektörleri adım adım ekrana yazar (λI − A, satır işlemleri, Ç).
def ozvektor_goster(A, l, sayac):
    """λ için (λI - A)X = 0 sistemini satır indirgemeyle çözer, temel özvektörleri döndürür."""
    n = A.satir_sayisi
    xs = [f"x_{{{i+1}}}" for i in range(n)]
    M = Matris.birim(n) * l - A
    baslik(f"Özvektör: λ = {l}")
    yaz(f"**$\\lambda = {L(l)}$ için** $(\\lambda I - A)X = 0$ sistemi. Önce $\\lambda I - A$, sonra λ yerine ${L(l)}$:")
    formul(r"\lambda I - A = " + L(karakteristik_matris(A)) + r"\;\xrightarrow{\;\lambda\, =\, " + L(l) + r"\;}\;"
           + L(M))

    # Gauss-Jordan
    R, piv, adimlar = satir_indirge(M)
    for ops, Mi in adimlar:
        formul(r"\xrightarrow{\;" + renkli(r",\;\; ".join(ops), "islem") + r"\;}\;" + L(Mi))

    # İndirgenmiş satırlardan denklemler: x_pivot = -Σ R[i, serbest]·x_serbest
    temel, serbest = sifir_uzayi(R, piv)
    denk = [f"{xs[pj]} = " + dogrusal_yazi([-R[i, f] for f in serbest], [xs[f] for f in serbest])
            for i, pj in enumerate(piv)]
    if denk:
        yaz("İndirgenmiş matristen **denklemler**:")
        formul(r"\begin{cases}" + r" \\ ".join(denk) + r"\end{cases}")
    yaz("Serbest değişken(ler): " + ", ".join(f"${xs[f]}$" for f in serbest)
        + f"  →  {len(serbest)} bağımsız özvektör.")
    genel = Matris.vektor([dogrusal_yazi([v[r] for v in temel], [xs[f] for f in serbest]) for r in range(n)])
    formul("X = " + L(Matris.vektor(xs)) + " = " + L(genel) + " = "
           + " + ".join(f"{xs[f]}{L(v)}" for f, v in zip(serbest, temel)))
    parametreler = ", ".join(xs[f] for f in serbest)
    formul(r"\text{Ç}_{\lambda = " + L(l) + r"} = \left\{\, " + " + ".join(f"{xs[f]}{L(v)}" for f, v in zip(serbest, temel))
           + r" \;:\; " + parametreler + r" \in \mathbb{R} \,\right\}")

    # Kesirden kurtar ve her özvektörü AP = λP ile kontrol et
    sonuc = []
    for v in temel:
        w, c = tam_sayili(v)
        isim = f"P_{{{sayac + len(sonuc)}}}"
        if c != 1:
            formul(f"{isim} = {L(c)}\\cdot{L(v)} = " + renkli(L(w), "vektor") +
                   r"\qquad(\text{kesirden kurtulmak için; özvektörün katı yine özvektördür})")
        else:
            formul(renkli(f"{isim} = {L(w)}", "vektor"))
        Av = A * w
        sagla((Av - w * l).tum_sifir_mi(),
              f"$A{isim} = {L(Av)} = {L(l)}\\cdot{L(w)} = \\lambda {isim}$")
        sonuc.append(w)
    return sonuc


# =============================================================================
# ADIM 6: GRAM-SCHMIDT   Qₖ = Pₖ - Σ <Pₖ, Qⱼ>/<Qⱼ, Qⱼ> · Qⱼ
# ADIM 7: BİRİM VEKTÖR   uᵢ = Qᵢ / ‖Qᵢ‖
# =============================================================================

# Ne işe yarar: Matris simetrik mi diye bakar (aᵢⱼ = aⱼᵢ).
def simetrik_mi(A):
    """A = Aᵀ mi? Köşegene göre karşılıklı elemanlar eşit mi (aᵢⱼ = aⱼᵢ)?
    Dönüş: (True, None) ya da (False, eşit olmayan ilk (i, j))"""
    n = A.satir_sayisi
    for i in range(n):
        for j in range(i + 1, n):
            if A[i, j] != A[j, i]:          # karşılıklı iki eleman farklı
                return False, (i, j)
    return True, None


# Ne işe yarar: İki vektör dik mi diye bakar (iç çarpım = 0).
def dik_mi(u, v):
    """İki vektör dik mi?  <u, v> = u₁v₁ + u₂v₂ + ... = 0"""
    return ic_carpim_degeri(u, v) == 0


# Ne işe yarar: Vektörü uzunluğuna bölüp birim vektör yapar (Q'nun sütunları).
def birim_yap(v):
    """Birim vektör: u = v / ‖v‖,  ‖v‖ = √<v, v>  (√ ondalığa çevrilmez)"""
    uzunluk, _ = norm(v)
    return v / uzunluk


# Ne işe yarar: Gram-Schmidt'in bir adımı: vektörden önceki yönlerdeki parçayı çıkarır, dik vektör verir.
def gs_adimi(v, oncekiler):
    """Gram-Schmidt'in TEK adımı (sadece hesap):
    Qₖ = Pₖ - Σ <Pₖ, Qⱼ>/<Qⱼ, Qⱼ> · Qⱼ
    Dönüş: (Qₖ, her Qⱼ için kullanılan oran)"""
    sonuc, oranlar = v, []
    for q in oncekiler:
        oran = ic_carpim_degeri(v, q) / ic_carpim_degeri(q, q)   # izdüşüm katsayısı
        sonuc = sonuc - q * oran                                  # o yöndeki parçayı çıkar
        oranlar.append(oran)
    return sonuc, oranlar


# Ne işe yarar: Gram-Schmidt'i adım adım ekrana yazar.
def gram_schmidt_goster(vektorler, isimler):
    """Gram-Schmidt adımlarını sayılarla yazar. isimler: [1, 2, ...] (P ve Q indeksleri)."""
    Q = []
    for a, (v, i) in enumerate(zip(vektorler, isimler)):
        if a == 0:
            formul(f"Q_{{{i}}} = P_{{{i}}} = {L(v)}")
            Q.append(v)
            continue
        sonuc, _ = gs_adimi(v, Q)                      # hesap burada, gerisi yazım
        sembol = [f"P_{{{i}}}"]
        sayi = [L(v)]
        for q, j in zip(Q, isimler[:a]):
            d1, _ = ic_carpim(v, q)
            d2, _ = ic_carpim(q, q)
            sembol.append(f"- \\frac{{\\langle P_{{{i}}}, Q_{{{j}}}\\rangle}}{{\\langle Q_{{{j}}}, Q_{{{j}}}\\rangle}} Q_{{{j}}}")
            sayi.append(f"- \\frac{{{L(d1)}}}{{{L(d2)}}}{L(q)}")
        formul(f"Q_{{{i}}} = " + " ".join(sembol))
        formul("= " + " ".join(sayi) + " = " + L(sonuc))
        w, c = tam_sayili(sonuc)
        if c != 1:
            formul(f"Q_{{{i}}} \\to {L(c)}\\cdot Q_{{{i}}} = {L(w)}"
                   r"\qquad(\text{yön aynı; zaten birim yapılacak})")
        Q.append(w)
    return Q


# Ne işe yarar: Vektörleri birim yapmayı adım adım ekrana yazar.
def normalize_goster(Q, isimler):
    """Her Qᵢ'yi uzunluğuna böler. ‖Qᵢ‖ genelde c·√m biçimindedir (Kok sınıfı)."""
    U, normlar = [], []
    for q, i in zip(Q, isimler):
        nr, ic = norm(q)
        u = q / nr
        formul(f"\\|Q_{{{i}}}\\| = \\sqrt{{{ic}}} = {L(nr)}"
               f"\\quad\\Rightarrow\\quad u_{{{i}}} = \\frac{{Q_{{{i}}}}}{{\\|Q_{{{i}}}\\|}} = "
               f"\\frac{{1}}{{{L(nr)}}}{L(q)} = {birim_matris_yazi([q], [nr])}")
        U.append(u)
        normlar.append(nr)
    return U, normlar


# =============================================================================
# ALGORİTMANIN SADE HÂLİ (ekrana hiçbir şey yazmadan)
#   Aşağıdaki kosegenlestir() aynı adımları her ayrıntıyı ekrana yazarak yapar.
#   kosegenlestir_sade() sadece hesaplar; "algoritmanın özü bu" diye anlatmak için.
# =============================================================================

# Ne işe yarar: Bir özdeğerin özvektörlerini bulur: λ yerine özdeğeri koyar, Gauss-Jordan ile çözer.
def ozvektorler(A, l):
    """λ özdeğerine ait temel özvektörler: (λI - A)X = 0 sisteminin çözümleri."""
    M = Matris.birim(A.satir_sayisi) * l - A  # λI - A'da λ yerine özdeğer (l) konur
    R, pivotlar, _ = satir_indirge(M)  # Gauss-Jordan
    temel, _ = sifir_uzayi(R, pivotlar)  # serbest değişkenlere 1 ver
    return [tam_sayili(v)[0] for v in temel]  # kesirden kurtar


# Ne işe yarar: Köşegenleştirmenin tamamı (ekrana yazmadan): P ve D'yi bulur.
def kosegenlestir_sade(A):
    """P⁻¹AP = D olacak şekilde (P, D) bulur. Köşegenleşmiyorsa ya da özdeğerler
    rasyonel değilse None döndürür."""
    n = A.satir_sayisi

    # Adım 1: karakteristik polinom  det(λI - A)
    p = karakteristik_polinom(A)

    # Adım 2: özdeğerler = polinomun kökleri (rasyonel kök teoremi)
    kokler, _ = rasyonel_kokler(p)  # {kök: kaç kez}
    if sum(kokler.values()) < n:
        return None  # √ ya da karmaşık kök var

    # Adım 3 + 4: her özdeğer için özvektörler, katlılık kontrolü
    sutunlar, kosegen = [], []
    for l in sorted(kokler):
        vs = ozvektorler(A, l)
        if len(vs) < kokler[l]:  # geometrik < cebirsel
            return None  # → köşegenleşmez
        sutunlar += vs
        kosegen += [l] * len(vs)

    # Adım 5: P = [özvektörler],  D = diag(özdeğerler),  sağlama P⁻¹AP = D
    P = Matris.sutunlardan(sutunlar)
    D = Matris.kosegen(kosegen)
    if ters(P) * A * P != D:
        raise ArithmeticError("sağlama tutmadı")
    return P, D


# =============================================================================
# ANA FONKSİYON
# =============================================================================

# Ne işe yarar: Köşegenleştirmenin tamamını adım adım ekrana yazar (çözümlü sorulardaki ana fonksiyon).
def kosegenlestir(A, ad="A"):
    """Bir matrisi adım adım köşegenleştirir, tüm sağlamaları yapar.
    Dönüş: sözlük (kosegen, simetrik, ozd, P, Pinv, D, Pint, Pint_inv) ya da None."""
    n = A.satir_sayisi
    simetrik, _ = simetrik_mi(A)

    # ---- Adım 1 ----
    baslik("Adım 1: Karakteristik polinom")
    p = karakteristik_goster(A)

    # ---- Adım 2 ----
    baslik("Adım 2: Özdeğerler ve iz / determinant sağlaması")
    kokler, tamam, kalan = ozdegerleri_bul(p, n)
    if not tamam:
        bulunan = [L(r) for r in sorted(kokler) for _ in range(kokler[r])]
        uyari("Bu matrisin özdeğerlerinin hepsi rasyonel değil (√ ya da karmaşık sayı içeriyor), "
              "adım adım çözüm yalnızca rasyonel özdeğerler için gösteriliyor. Özdeğerler: "
              + ", ".join(f"${r}$" for r in bulunan + _kapali_olmayan_kokler(kalan)))
        return None
    sirali = sorted(kokler)
    ozd = [r for r in sirali for _ in range(kokler[r])]       # katlı kökler tekrar yazılır
    kok_kume = r",\; ".join(L(r) for r in sirali)
    formul(r"\Delta_A(\lambda) = 0 \;\Rightarrow\; " + carpanli_yazi(kokler, kalan) + r" = 0"
           + r"\;\Rightarrow\; \text{Ç} = \{" + kok_kume + r"\}")
    formul(r"\det(\lambda I - A) = 0 \;\Rightarrow\; "
           + renkli(r",\;\; ".join(f"\\lambda_{{{i+1}}} = {L(l)}" for i, l in enumerate(ozd)), "ozdeger"))

    ozdeger_sagla(A, ozd)                                    # toplam = iz,  çarpım = det
    detA = A.det()
    if detA == 0:
        bilgi("0 bir özdeğer → $\\det A = 0$ → A tersinir **değil**.")

    # ---- Adım 3: her özdeğer için özvektörler ----
    vektorler, gruplar, gtablo = [], {}, []
    for l in sirali:
        temel = ozvektor_goster(A, l, len(vektorler) + 1)
        gruplar[l] = list(range(len(vektorler), len(vektorler) + len(temel)))
        vektorler += temel
        gtablo.append((l, kokler[l], len(temel)))

    # ---- Adım 4: köşegenleşebilirlik ----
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
    isimler = list(range(1, n + 1))

    if simetrik:
        sonuc = _simetrik_yol(A, ozd, vektorler, gruplar, D, isimler, n)
    else:
        sonuc = _genel_yol(A, ozd, vektorler, D, n)
    sonuc["A"] = A
    return sonuc


# Ne işe yarar: Simetrik matrisin yolu: Gram-Schmidt, birim vektör, Q, QᵀAQ = D.
def _simetrik_yol(A, ozd, vektorler, gruplar, D, isimler, n):
    """Simetrik matris: dik özvektörler → Q ortogonal, Q⁻¹ = Qᵀ."""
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
    for i in range(n):
        for j in range(i + 1, n):
            d, yazi = ic_carpim(Q[i], Q[j])
            tum_dik &= d == 0
            formul(f"\\langle Q_{{{i+1}}}, Q_{{{j+1}}}\\rangle = {yazi} = {L(d)}")
    sagla(tum_dik, "Tüm $Q_i$ vektörleri birbirine dik (iç çarpımları 0).")

    baslik("Adım 7: Birim vektör yapma (normalizasyon) ve Q matrisi")
    U, normlar = normalize_goster(Q, isimler)
    Qm = Matris.sutunlardan(U)                       # elemanları c·√m biçiminde
    Q_yazi = birim_matris_yazi(Q, normlar)
    formul("Q = [u_1\\; u_2\\; \\cdots] = " + renkli(Q_yazi, "sonuc"))
    QtQ = Qm.T * Qm
    formul("Q^T Q = " + L(QtQ))
    sagla(QtQ == Matris.birim(n), "$Q^TQ = I$ → Q ortogonal, yani $Q^{-1} = Q^T$ (ters almaya gerek yok).")
    QtAQ = Qm.T * A * Qm
    formul("Q^T A\\, Q = " + renkli(L(QtAQ), "sonuc") + " = D")
    sagla(QtAQ == D, "$Q^TAQ = D$; köşegende özdeğerler, Q'nun sütun sırasıyla aynı sırada.")
    Pint = Matris.sutunlardan(Q)                     # dik ama birim olmayan, tam sayılı hâli
    return dict(kosegen=True, simetrik=True, ozd=ozd, P=Qm, Pinv=Qm.T, D=D,
                Pint=Pint, Pint_inv=ters(Pint), Q_yazi=Q_yazi)


# Ne işe yarar: Ekran için: [P | I] gibi genişletilmiş matrisi yazar.
def genis_yazi(M, n):
    """[ sol | sağ ] biçiminde genişletilmiş matris (ilk n sütun solda)."""
    satirlar = [" & ".join(L(x, False) for x in M.satir_al(i)) for i in range(M.satir_sayisi)]
    return (r"\left[\begin{array}{" + "c" * n + "|" + "c" * (M.sutun_sayisi - n) + "}"
            + r" \\ ".join(satirlar) + r"\end{array}\right]")


# Ne işe yarar: P⁻¹'i [P | I] → [I | P⁻¹] ile adım adım ekrana yazar.
def ters_goster(M, ad="P"):
    """[M | I] → Gauss-Jordan (satır işlemleri tek tek) → [I | M⁻¹]. Tersi yoksa None."""
    n = M.satir_sayisi
    I = Matris.birim(n)
    genis = Matris([M.satir_al(i) + I.satir_al(i) for i in range(n)])
    yaz(f"**${ad}^{{-1}}$ (Gauss-Jordan):** $[\\,{ad} \\mid I\\,]$ yazılır; sol taraf $I$ olana kadar satır işlemi "
        f"yapılır, sağda ${ad}^{{-1}}$ kalır.")
    formul(f"[\\,{ad} \\mid I\\,] = " + genis_yazi(genis, n))
    R, pivotlar, adimlar = satir_indirge(genis)
    for ops, Mi in adimlar:
        formul(r"\xrightarrow{\;" + renkli(r",\;\; ".join(ops), "islem") + r"\;}\;" + genis_yazi(Mi, n))
    if pivotlar[:n] != list(range(n)):
        hata(f"Sol taraf $I$ olmadı → ${ad}$ tersinir değil.")
        return None
    Minv = Matris([R.satir_al(i)[n:] for i in range(n)])
    formul(f"{ad}^{{-1}} = " + renkli(L(Minv), "sonuc"))
    sagla(M * Minv == I, f"${ad}\\,{ad}^{{-1}} = I$.")
    return Minv


# Ne işe yarar: Simetrik olmayan matrisin yolu: P, P⁻¹, P⁻¹AP = D.
def _genel_yol(A, ozd, vektorler, D, n):
    """Simetrik olmayan matris: P = [P₁ P₂ ...], P⁻¹ Gauss-Jordan ile hesaplanır."""
    baslik("Adım 5: P matrisi ve P⁻¹AP = D")
    yaz("Matris simetrik **değil**, bu yüzden özvektörlerin dik olması gerekmez ve $P^{-1}$ gerçekten hesaplanmalıdır "
        "($Q^T$ kısayolu yok).")
    ornek = [(i, j) for i in range(n) for j in range(i + 1, n) if ic_carpim(vektorler[i], vektorler[j])[0] != 0]
    if ornek:
        i, j = ornek[0]
        d, yazi = ic_carpim(vektorler[i], vektorler[j])
        bilgi(f"Örnek: $\\langle P_{i+1}, P_{j+1}\\rangle = {yazi} = {L(d)} \\ne 0$ → simetrik olmayan matriste "
              "özvektörler dik değil.")
    Pint = Matris.sutunlardan(vektorler)
    detP = Pint.det()
    formul("P = [P_1\\; P_2\\; \\cdots] = " + renkli(L(Pint), "vektor") + f",\\qquad \\det P = {L(detP)}")
    sagla(detP != 0, "$\\det P \\ne 0$ → sütunlar lineer bağımsız, P tersinir.")
    Pinv = ters_goster(Pint, "P")                    # [P | I] → [I | P⁻¹]  (adım adım)
    PAP = Pinv * A * Pint
    formul("P^{-1}AP = " + renkli(L(PAP), "sonuc") + " = D")
    sagla(PAP == D, "$P^{-1}AP = D$; köşegende özdeğerler, P'nin sütun sırasıyla aynı sırada.")
    sagla((A * Pint - Pint * D).tum_sifir_mi(), "$AP = PD$ (her sütun için $AP_i = \\lambda_i P_i$).")
    return dict(kosegen=True, simetrik=False, ozd=ozd, P=Pint, Pinv=Pinv, D=D,
                Pint=Pint, Pint_inv=Pinv)


# =============================================================================
# ÖZET: Aᵏ = P Dᵏ P⁻¹  ve  e^(At) = P e^(Dt) P⁻¹
# =============================================================================

# Ne işe yarar: e^(At) = P e^(Dt) P⁻¹ matrisini kurar.
def ustel_matris(r):
    """e^(At) = P · diag(e^(λ₁t), ..., e^(λₙt)) · P⁻¹  (elemanlar UstelToplam)."""
    eDt = kose([UstelToplam.terim(l) for l in r["ozd"]])
    return r["Pint"] * eDt * r["Pint_inv"]


# Ne işe yarar: Bir elemanın t = 0'daki değerini verir (sağlama için).
def t_sifirda(x):
    """Bir elemanın t = 0'daki değeri (UstelToplam ise e^(λ·0) = 1)."""
    return x.t_sifirda().get(None, 0) if isinstance(x, UstelToplam) else x


# Ne işe yarar: Sonucu özetler: P, D, Aᵏ, e^(At).
def ozet_goster(r):
    """Son gösterim: P/Q, D, Aᵏ ve e^{At} yazımı."""
    baslik("Özet: köşegen form, kuvvet ve üstel")
    P, D = r["P"], r["D"]
    ad, adinv = ("Q", "Q^T") if r["simetrik"] else ("P", "P^{-1}")
    Dk = kose([kuvvet_yazi(l) or "1" for l in r["ozd"]])
    eDt = kose([ustel_yazi(l) or "1" for l in r["ozd"]])
    formul(f"{ad} = {r.get('Q_yazi') or L(P)},\\qquad D = {L(D)}")
    formul(f"{adinv}\\,A\\,{ad} = D \\quad\\Longleftrightarrow\\quad A = {ad}\\,D\\,{adinv}")
    formul(f"A^k = {ad}\\,D^k\\,{adinv},\\qquad D^k = {L(Dk)}")
    formul(f"e^{{At}} = {ad}\\,e^{{Dt}}\\,{adinv},\\qquad e^{{Dt}} = {L(eDt)}")
    eAt = ustel_matris(r)
    formul("e^{At} = " + L(eAt))
    sagla(eAt.uygula(t_sifirda) == Matris.birim(D.satir_sayisi), "$e^{A\\cdot 0} = I$.")
    ters_ozet(r)
    return eAt


# Ne işe yarar: A⁻¹ = P D⁻¹ P⁻¹ ile A'nın tersini bulur.
def ters_ozet(r):
    """A⁻¹ = P D⁻¹ P⁻¹  (D⁻¹ = köşegendeki özdeğerlerin tersi). 0 özdeğerse A⁻¹ yok."""
    ad, adinv = ("Q", "Q^T") if r["simetrik"] else ("P", "P^{-1}")
    if 0 in r["ozd"]:
        bilgi("0 bir özdeğer → $D^{-1}$ yok → $A^{-1}$ **yok** (A tersinir değil).")
        return None
    Dinv = kose([1 / l for l in r["ozd"]])
    Ainv = r["Pint"] * Dinv * r["Pint_inv"]
    formul(f"A^{{-1}} = {ad}\\,D^{{-1}}\\,{adinv},\\qquad D^{{-1}} = {L(Dinv)}"
           r"\quad(\text{köşegende } 1/\lambda_i)")
    formul("A^{-1} = " + renkli(L(Ainv), "sonuc"))
    sagla(r["A"] * Ainv == Matris.birim(Ainv.satir_sayisi), "$A\\,A^{-1} = I$.")
    return Ainv
