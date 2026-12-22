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
    carpanli_yazi, dogrusal_yazi, ikinci_derece_kok_yazi, kuvvet_yazi, ustel_yazi,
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
#   Elementer satır işlemleriyle, (λ - r) çarpanlarını DIŞARI ALARAK.
#   λ², λ³ hiç oluşmaz; determinant doğrudan çarpanlarıyla çıkar.
#
#   Fikir: λ yerine r koyunca matris tekil oluyorsa (det = 0), satırlar arasında
#   bir bağıntı vardır:  y₁R₁ + y₂R₂ + ... = 0.  Aynı birleşimi λ'lı matriste yaparsak
#       Rₖ → Rₖ + Σ yᵢ·Rᵢ     ⇒     Rₖ'nin her elemanı (λ - r)'nin katı olur.
#   (λ - r)'yi determinanttan dışarı alırız; Rₖ sabit sayılara döner.
#   Sabit satırı pivot yapıp altını sıfırlarız; elemanlar 1. dereceden kalır. Tekrar.
# =============================================================================

def karakteristik_matris(A):
    """λI - A : köşegende (λ - aᵢᵢ), diğer yerlerde -aᵢⱼ. Elemanlar polinomdur."""
    n = A.satir_sayisi
    return Matris([[(lam if i == j else Polinom([0])) - A[i, j] for j in range(n)] for i in range(n)])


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


def _deger(x, r):
    """Elemanın λ = r'deki değeri."""
    return x.deger(r) if isinstance(x, Polinom) else x


def _cikar(x, r):
    """x = (λ - r)·c ise c sayısını döndürür."""
    return bol(Polinom.yap(x), Polinom([-r, 1]))[0].k[0]


def carpan_ayirarak_indir(M, adaylar):
    """λI - A'yı üst üçgene getirir; her adımda bir (λ - r) çarpanını dışarı alır.
    Sonunda:  det = işaret · (dışarı alınan çarpanlar) · (köşegendeki sabitler)"""
    U = M.kopya()
    n = U.satir_sayisi
    adimlar, carpanlar, isaret = [], [], 1

    def kaydet(islem):
        adimlar.append((islem, U.kopya(), list(carpanlar), isaret, s))

    s = 0                                                 # aktif bloğun ilk satırı (sütunu)
    while s < n:
        blok = range(s, n)
        deger_al = lambda r: Matris([[_deger(U[i, j], r) for j in blok] for i in blok])

        # 1) λ = r koyunca blok tekil mi?  (det = 0 ise r bir özdeğer)
        r = next((a for a in adaylar if deger_al(a).det() == 0), None)
        if r is None:                                     # rasyonel kök kalmadı
            break
        Mr = deger_al(r)

        # 2) satır bağıntısı:  yᵀ·Mr = 0   (Mrᵀ'nin sıfır uzayı), tam sayılı yapılır
        Rt, piv, _ = satir_indirge(Mr.T)
        secenekler = []
        for v in sifir_uzayi(Rt, piv)[0]:
            y = tam_sayili(v)[0]
            y = {s + i: y[i, 0] for i in range(len(blok)) if y[i, 0] != 0}
            for k in y:                                   # Rₖ değişecek satır
                w = [0] * n
                for i, yi in y.items():
                    w = [a + Fraction(yi, y[k]) * b for a, b in zip(w, U.satir_al(i))]
                w = [_cikar(x, r) for x in w]
                puan = (w[s] == 0, abs(y[k]) != 1, len(y), abs(w[s]) != 1, k)
                secenekler.append((puan, y, k))
        _, y, k = min(secenekler, key=lambda t: t[0])
        if y[k] < 0:                                      # Rₖ'nin katsayısı pozitif olsun
            y = {i: -yi for i, yi in y.items()}
        if len(blok) > 1:
            kaydet(("bagint", r, Mr, y, k))

        # 3) Rₖ → Rₖ + (yᵢ/yₖ)·Rᵢ   (her işlem ayrı adım)
        for i, yi in y.items():
            if i != k:
                c = Fraction(yi, y[k])
                U.satir_koy(k, [a + c * b for a, b in zip(U.satir_al(k), U.satir_al(i))])
                kaydet(("ekle", k, i, c))

        # 4) Rₖ'nin her elemanı (λ - r)'nin katı → dışarı al
        U.satir_koy(k, [_cikar(x, r) for x in U.satir_al(k)])
        carpanlar.append(r)
        kaydet(("cikar", k, r))

        # 5) sabit satırı bloğun en üstüne al (satır/sütun değiştirmek işareti değiştirir)
        if k != s:
            U.satir_degistir(s, k)
            isaret = -isaret
            kaydet(("degistir", s, k))
        if U[s, s] == 0:
            j = next(j for j in blok if U[s, j] != 0)
            for i in range(n):
                U[i, s], U[i, j] = U[i, j], U[i, s]
            isaret = -isaret
            kaydet(("sutun_degistir", s, j))

        # 6) sabit pivotun altını sıfırla:  Rᵢ → Rᵢ - (aᵢ/pivot)·Rₛ
        pivot = U[s, s]
        for i in range(s + 1, n):
            if U[i, s] != 0:
                c = Polinom.yap(U[i, s]) * (-1 / pivot)
                c = c.k[0] if c.sabit_mi() else c
                U.satir_koy(i, [x + c * b for x, b in zip(U.satir_al(i), U.satir_al(s))])
                kaydet(("ekle", i, s, c))
        if s < n - 1:                                     # 7) 1. sütuna göre aç → minöre geç
            kaydet(("minor", s, pivot))
        s += 1
    return dict(adimlar=adimlar, carpanlar=carpanlar, isaret=isaret, U=U, s=s)


def _kalan_blok(sonuc):
    U, s, n = sonuc["U"], sonuc["s"], sonuc["U"].satir_sayisi
    return Matris([[U[i, j] for j in range(s, n)] for i in range(s, n)])


def ayrisimdan_polinom(sonuc):
    """det = işaret · Π(λ - r) · köşegen · (kalan blok)  →  polinom (içeride; ekrana açılmaz)."""
    p = Polinom([sonuc["isaret"]])
    for r in sonuc["carpanlar"]:
        p = p * Polinom([-r, 1])
    for i in range(sonuc["s"]):
        p = p * sonuc["U"][i, i]
    if sonuc["s"] < sonuc["U"].satir_sayisi:
        p = p * _kalan_blok(sonuc).det()
    return Polinom.yap(p)


def karakteristik_polinom(A):
    M = karakteristik_matris(A)
    return ayrisimdan_polinom(carpan_ayirarak_indir(M, ozdeger_adaylari(A)))


# ---- ekrana yazma ----

def _satir_adi(i):
    return f"R_{{{i+1}}}"


def islem_yazi(islem):
    """Bir satır işlemini yazıya çevirir."""
    tur = islem[0]
    if tur == "degistir":
        return f"R_{{{islem[1]+1}}} \\leftrightarrow R_{{{islem[2]+1}}}"
    if tur == "sutun_degistir":
        return f"C_{{{islem[1]+1}}} \\leftrightarrow C_{{{islem[2]+1}}}"
    if tur == "cikar":
        _, i, r = islem
        return f"R_{{{i+1}}}\\text{{'den }}{par(lam - r)}\\text{{ dışarı}}"
    _, i, j, k = islem
    if isinstance(k, Polinom) and not k.sabit_mi():
        return f"R_{{{i+1}}} \\to R_{{{i+1}}} + {par(k)}R_{{{j+1}}}"
    k = k.k[0] if isinstance(k, Polinom) else k
    isaret = "-" if k < 0 else "+"
    kat = "" if abs(k) == 1 else L(abs(k))
    return f"R_{{{i+1}}} \\to R_{{{i+1}}} {isaret} {kat}R_{{{j+1}}}"


def _bagint_yazi(y):
    """{0: 1, 1: -3} → R_1 - 3R_2"""
    parca = []
    for i, yi in sorted(y.items()):
        kat = "" if abs(yi) == 1 else str(abs(yi))
        isaret = "-" if yi < 0 else "+"
        parca.append(("-" if yi < 0 else "") + f"{kat}R_{{{i+1}}}" if not parca else f" {isaret} {kat}R_{{{i+1}}}")
    return "".join(parca)


def _onek(carpanlar, isaret, sabit=1):
    """Determinantın önünde biriken çarpanlar: işaret · sabit · (λ - r)..."""
    sabit = sabit * isaret
    yazi = "".join(par(lam - r) for r in carpanlar)
    if sabit == 1:
        return yazi
    if sabit == -1:
        return "-" + yazi
    return L(sabit) + (r"\," + yazi if yazi else r"\cdot ")


def _blok(M, s):
    """M'nin s. satır/sütundan başlayan alt matrisi (o anda üzerinde çalışılan minör)."""
    n = M.satir_sayisi
    return Matris([[M[i, j] for j in range(s, n)] for i in range(s, n)])


def _goster(B):
    """1x1 minör |a| mutlak değerle karışmasın diye (a) diye yazılır."""
    return par(B[0, 0]) if B.satir_sayisi == 1 else vmat(B)


def _kaydir(islem, s):
    """Satır numaralarını minörün kendi numaralarına çevirir (R₂ → R₁ gibi)."""
    tur = islem[0]
    if tur in ("degistir", "sutun_degistir"):
        return (tur, islem[1] - s, islem[2] - s)
    if tur == "cikar":
        return (tur, islem[1] - s, islem[2])
    return (tur, islem[1] - s, islem[2] - s, islem[3])


def ayrisim_goster(M, adaylar, ad=r"\lambda I - A"):
    """Çarpan çıkararak indirgemeyi adım adım yazar. Sütunun altı sıfırlanınca o sütuna göre
    açılıp minöre geçilir. Dönüş: (kökler {r: kaç kez}, kalan polinom)."""
    sonuc = carpan_ayirarak_indir(M, adaylar)
    n = M.satir_sayisi
    denenen = set()
    formul(f"\\det({ad}) = " + vmat(M))
    for islem, Mi, carp, isaret, s in sonuc["adimlar"]:
        sabit = Fraction(1)
        for i in range(s):
            sabit *= Mi[i, i]
        if islem[0] == "bagint":
            _, r, Mr, y, k = islem
            carpan = f"$(\\lambda {'-' if r >= 0 else '+'} {L(abs(r))})$"
            if r not in denenen:
                yaz(f"**Neden λ = {L(r)}?** {L(r)}, özdeğer adaylarından biri (det A'nın böleni). λ yerine {L(r)} koyunca "
                    f"determinant 0 çıkıyor, yani matris tekil: satırlar arasında bir bağıntı var. Aynı bağıntıyı λ'lı "
                    f"matriste uygulayınca ${_satir_adi(k - s)}$ satırının her elemanı λ = {L(r)}'de 0 olur, "
                    f"yani hepsi {carpan}'in katıdır → {carpan}'i dışarı alırız.")
            else:
                yaz(f"**λ = {L(r)} yine deneniyor** (kök birden fazla kez olabilir): minör yine tekil "
                    f"→ bir {carpan} daha dışarı çıkacak.")
            denenen.add(r)
            formul(f"\\lambda = {L(r)}:\\;" + L(Mr) + r"\qquad "
                   + renkli(_bagint_yazi({i - s: v for i, v in y.items()}) + " = 0", "islem"))
            continue
        if islem[0] == "minor":
            _, s0, pivot = islem
            yaz("1. sütunun altı sıfır → **1. sütuna göre açıyoruz**: pivot çarpı minörü.")
            formul(r"\xrightarrow{\;" + renkli(r"\text{1. sütuna göre aç}", "islem") + r"\;}\;"
                   + _onek(carp, isaret, sabit) + r"\cdot " + par(pivot) + _goster(_blok(Mi, s0 + 1)))
            continue
        if islem[0] == "cikar" and s == n - 1:          # son 1x1 minör: sonuç satırında görünür
            continue
        formul(r"\xrightarrow{\;" + renkli(islem_yazi(_kaydir(islem, s)), "islem") + r"\;}\;"
               + _onek(carp, isaret, sabit) + vmat(_blok(Mi, s)))

    U, s = sonuc["U"], sonuc["s"]
    kokler = {}
    for r in sonuc["carpanlar"]:
        kokler[r] = kokler.get(r, 0) + 1
    sabit = Fraction(sonuc["isaret"])
    for i in range(s):
        sabit *= U[i, i]
    kalan = Polinom([1])
    if s < n:
        kalan = Polinom.yap(_kalan_blok(sonuc).det())
        yaz("Kalan minörde rasyonel kök yok; onun determinantı doğrudan alınır (kökleri √ ya da karmaşık).")
    onek = _onek(sonuc["carpanlar"], 1, sabit)
    if s < n:
        onek = (onek + r"\," if onek not in ("", "-") else onek) + par(kalan)
    formul(f"\\det({ad}) = " + onek + " = " + renkli(carpanli_yazi(kokler, kalan * sabit), "sonuc"))
    return kokler, kalan * sabit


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

def carpanlari(p):
    """p = (λ - r₁)^m₁ ... · kalan  biçimi için (kökler, kalan) döndürür."""
    kokler, _ = rasyonel_kokler(p)
    urun = Polinom([1])
    for r, m in kokler.items():
        urun = urun * Polinom([-r, 1]) ** m
    return kokler, bol(p, urun)[0]


def ozdegerleri_bul(p, n):
    """Rasyonel kök teoremiyle kökleri bulur. tamam = n kökün hepsi rasyonel mi?"""
    kokler, kalan = carpanlari(p)
    return kokler, sum(kokler.values()) == n, kalan


def _kapali_olmayan_kokler(kalan):
    """Rasyonel olmayan kökleri yazı olarak verir (2. derece ise tam, değilse yaklaşık)."""
    if kalan.derece() == 2:
        return [ikinci_derece_kok_yazi(*k) for k in ikinci_derece_kokler(kalan)]
    return [f"{z.real:.6g}" + (f" {'+' if z.imag >= 0 else '-'} {abs(z.imag):.6g}i" if abs(z.imag) > 1e-9 else "")
            for z in sayisal_kokler(kalan)]


# =============================================================================
# ADIM 3: ÖZVEKTÖRLER  (λI - A)X = 0
# =============================================================================

def ozvektor_goster(A, l, sayac):
    """λ için (λI - A)X = 0 sistemini satır indirgemeyle çözer, temel özvektörleri döndürür."""
    n = A.satir_sayisi
    xs = [f"x_{{{i+1}}}" for i in range(n)]
    M = Matris.birim(n) * l - A
    baslik(f"Özvektör: λ = {l}")
    yaz(f"**$\\lambda = {L(l)}$ için** $(\\lambda I - A)X = 0$ sistemi:")
    formul(f"{par(l)}I - A = " + L(M))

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
#   Aşağıdaki kosegenlestir() aynı adımları her ayrıntıyı tahtaya yazarak yapar.
#   kosegenlestir_sade() sadece hesaplar; "algoritmanın özü bu" diye anlatmak için.
# =============================================================================

def ozvektorler(A, l):
    """λ özdeğerine ait temel özvektörler: (λI - A)X = 0 sisteminin çözümleri."""
    M = Matris.birim(A.satir_sayisi) * l - A  # λI - A
    R, pivotlar, _ = satir_indirge(M)  # Gauss-Jordan
    temel, _ = sifir_uzayi(R, pivotlar)  # serbest değişkenlere 1 ver
    return [tam_sayili(v)[0] for v in temel]  # kesirden kurtar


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

def kosegenlestir(A, ad="A"):
    """Bir matrisi adım adım köşegenleştirir, tüm sağlamaları yapar.
    Dönüş: sözlük (kosegen, simetrik, ozd, P, Pinv, D, Pint, Pint_inv) ya da None."""
    n = A.satir_sayisi
    simetrik = A == A.T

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

    # Sağlama 1: iz = özdeğerler toplamı
    iz = A.iz()
    iz_yazi = " + ".join(par(A[i, i]) for i in range(n))
    sagla(iz == sum(ozd),
          f"$\\mathrm{{iz}}(A) = {iz_yazi} = {L(iz)}$ ve "
          f"$\\lambda_1 + \\dots + \\lambda_{n} = {' + '.join(par(l) for l in ozd)} = {L(sum(ozd))}$  "
          "(köşegen toplamı = özdeğerler toplamı)")
    # Sağlama 2: determinant = özdeğerler çarpımı
    detA = A.det()
    carpim = Fraction(1)
    for l in ozd:
        carpim *= l
    sagla(detA == carpim,
          f"$\\det A = {L(detA)}$ ve $\\lambda_1 \\cdots \\lambda_{n} = "
          f"{' '.join(par(l) for l in ozd)} = {L(carpim)}$  (determinant = özdeğerler çarpımı)")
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


def genis_yazi(M, n):
    """[ sol | sağ ] biçiminde genişletilmiş matris (ilk n sütun solda)."""
    satirlar = [" & ".join(L(x, False) for x in M.satir_al(i)) for i in range(M.satir_sayisi)]
    return (r"\left[\begin{array}{" + "c" * n + "|" + "c" * (M.sutun_sayisi - n) + "}"
            + r" \\ ".join(satirlar) + r"\end{array}\right]")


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

def ustel_matris(r):
    """e^(At) = P · diag(e^(λ₁t), ..., e^(λₙt)) · P⁻¹  (elemanlar UstelToplam)."""
    eDt = kose([UstelToplam.terim(l) for l in r["ozd"]])
    return r["Pint"] * eDt * r["Pint_inv"]


def t_sifirda(x):
    """Bir elemanın t = 0'daki değeri (UstelToplam ise e^(λ·0) = 1)."""
    return x.t_sifirda().get(None, 0) if isinstance(x, UstelToplam) else x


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
