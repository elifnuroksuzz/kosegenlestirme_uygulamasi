"""KÖŞEGENLEŞTİRME ALGORİTMASI (adım adım, tüm sağlamalarla).

Ana fonksiyon: kosegenlestir(A). Sırasıyla:
  Adım 1  Karakteristik polinom      det(λI - A)        → karakteristik_goster (elementer satır işlemleri)
  Adım 2  Özdeğerler                 polinomun kökleri  → ozdegerleri_bul
          Sağlama: iz(A) = Σλ,  det(A) = Πλ
  Adım 3  Özvektörler                (λI - A)X = 0      → ozvektor_goster  (Gauss-Jordan)
          Sağlama: AP = λP
  Adım 4  Köşegenleşir mi?           geometrik = cebirsel katlılık mı?
  Adım 5+ Simetrikse:   iç çarpımlar → Gram-Schmidt → birim vektör → Q,  QᵀQ = I,  QᵀAQ = D
          Değilse:      P = [P₁ P₂ ...],  det P ≠ 0,  P⁻¹ (Gauss-Jordan),  P⁻¹AP = D
Sonda: ozet_goster → Aᵏ = PDᵏP⁻¹ ve e^(At) = Pe^(Dt)P⁻¹

Hesapların hepsi kendi yazdığımız Matris / Polinom / Kok sınıflarıyla yapılır.
"""

from fractions import Fraction

from cekirdek.latex import (
    carpanli_yazi, dogrusal_yazi, ikinci_derece_kok_yazi, kuvvet_yazi, ustel_yazi,
)
from cekirdek.matris import Matris, ic_carpim_degeri, ust_ucgene_indir
from cekirdek.polinom import Polinom, bol, ebob, ikinci_derece_kokler, rasyonel_kokler, sayisal_kokler
from cekirdek.satir_indirgeme import satir_indirge, sifir_uzayi, ters
from cekirdek.sunum import basari, bilgi, hata, renkli, uyari
from cekirdek.ustel import UstelToplam
from cekirdek.yardimci import (
    L, baslik, birim_matris_yazi, formul, ic_carpim, kose, lam, norm, par, sagla, tam_sayili, vmat, yaz,
)


# =============================================================================
# ADIM 1: KARAKTERİSTİK POLİNOM  det(λI - A)
# =============================================================================

def karakteristik_matris(A):
    """λI - A : köşegende (λ - aᵢᵢ), diğer yerlerde -aᵢⱼ. Elemanlar polinomdur."""
    n = A.satir_sayisi
    return Matris([[(lam if i == j else Polinom([0])) - A[i, j] for j in range(n)] for i in range(n)])


def karakteristik_polinom(A):
    return karakteristik_matris(A).det()


def _ortak_carpan_bul(M):
    """Derste yapıldığı gibi (3x3): bir satır ya da sütun işlemiyle tüm elemanları aynı
    (λ - r) çarpanını içeren bir satır/sütun oluşturmaya çalışır.
    Bütün adayları dener, en sade olanı seçer. Bulamazsa None.

    Bir satırın ortak çarpanı = elemanlarının polinom ebobu (Öklid algoritması)."""
    adaylar = []
    for tur in ("R", "C"):                               # R: satır, C: sütun işlemi
        X = M if tur == "R" else M.T
        for i in range(3):
            secenekler = [(None, 0)] + [(j, s) for j in range(3) if j != i for s in (1, -1)]
            for j, s in secenekler:
                # yeni satır: Rᵢ  ya da  Rᵢ ± Rⱼ
                yeni = X.satir_al(i) if j is None else [a + s * b for a, b in zip(X.satir_al(i), X.satir_al(j))]
                if all(e == 0 for e in yeni):
                    continue
                g = Polinom([0])
                for e in yeni:
                    g = ebob(g, e)
                if g.derece() < 1:                       # ortak çarpan yok
                    continue
                # her eleman g'nin sabit katı olmalı: e = kalan · g
                kalan = []
                for e in yeni:
                    bolum, artik = bol(e, g)
                    if not artik.sifir_mi() or not bolum.sabit_mi():
                        break
                    kalan.append(bolum.k[0])
                else:
                    if not any(abs(e) == 1 for e in kalan if e != 0):
                        continue
                    puan = (sum(1 for e in kalan if e != 0), j is not None, tur == "C")
                    adaylar.append((puan, tur, i, j, s, g, kalan))
    if not adaylar:
        return None
    return min(adaylar, key=lambda a: a[0])


def _ortak_carpan_goster(M):
    """Ortak çarpan yöntemiyle det(λI - A) hesabını tahtaya yazar. Başarırsa True."""
    aday = _ortak_carpan_bul(M)
    if aday is None:
        return False
    _, tur, i, j, s, g, kalan = aday
    diger = "C" if tur == "R" else "R"
    X = M.kopya() if tur == "R" else M.T
    yaz("Derste yapıldığı gibi: bir satır/sütun işlemiyle **ortak çarpan** oluşturup dışarı alıyoruz "
        "($\\det A = \\det A^T$ olduğu için sütun işlemi de serbest), sonra sıfır üretip o satıra göre açıyoruz.")
    goster = (lambda Y: Y) if tur == "R" else (lambda Y: Y.T)
    formul(r"\det(\lambda I - A) = " + vmat(M))

    # 1) satır/sütun işlemi
    if j is not None:
        X.satir_koy(i, [a + s * b for a, b in zip(X.satir_al(i), X.satir_al(j))])
        isaret = "+" if s > 0 else "-"
        islem = f"{tur}_{{{i+1}}} \\to {tur}_{{{i+1}}} {isaret} {tur}_{{{j+1}}}"
        formul("= " + vmat(goster(X)) + r"\qquad" + renkli(r"(" + islem + r")", "islem"))

    # 2) ortak çarpanı dışarı al
    X.satir_koy(i, [Polinom([c]) for c in kalan])
    gL = renkli(par(g), "ozdeger")
    formul("= " + gL + vmat(goster(X)) + r"\qquad(\text{ortak çarpan dışarı})")

    # 3) sıfır üret: pivot olarak ±1 olan sütunu kullan
    pv = next(c for c in range(3) if abs(kalan[c]) == 1)
    islemler = []
    for q in range(3):
        if q != pv and kalan[q] != 0:
            kat = kalan[q] / kalan[pv]
            X.sutun_koy(q, [a - kat * b for a, b in zip(X.sutun_al(q), X.sutun_al(pv))])
            isaret = "-" if kat > 0 else "+"
            k_yazi = "" if abs(kat) == 1 else L(abs(kat))
            islemler.append(f"{diger}_{{{q+1}}} \\to {diger}_{{{q+1}}} {isaret} {k_yazi}{diger}_{{{pv+1}}}")
    if islemler:
        formul("= " + gL + vmat(goster(X)) + r"\qquad" + renkli(r"(" + r",\; ".join(islemler) + r")", "islem"))

    # 4) tek elemanı kalan satıra göre aç
    minor = X.minor(i, pv)
    isaret_us = i + pv + 2
    if tur == "C":
        minor = minor.T
    yon = "satırına" if tur == "R" else "sütununa"
    yaz(f"Şimdi {i+1}. {yon} göre açıyoruz (o satırda tek sıfır olmayan eleman kaldı):")
    formul("= " + gL + f"\\cdot (-1)^{{{isaret_us}}}\\cdot {par(kalan[pv])}" + vmat(minor))
    md = minor.det() * ((-1) ** isaret_us * kalan[pv])
    formul("= " + gL + par(md))
    sagla(g * md - M.det() == 0, "Ortak çarpan yöntemiyle bulunan sonuç, elementer satır işlemleriyle (üst üçgen) bulunan sonuçla aynı.")
    return True


def islem_yazi(islem):
    """Üst üçgen adımındaki bir satır işlemini yazıya çevirir."""
    tur = islem[0]
    if tur == "degistir":
        _, i, j = islem
        return f"R_{{{i+1}}} \\leftrightarrow R_{{{j+1}}}"
    if tur == "ekle":
        _, i, j, k = islem
        if isinstance(k, Polinom) and not k.sabit_mi():
            return f"R_{{{i+1}}} \\to R_{{{i+1}}} + {par(k)}R_{{{j+1}}}"
        k = k.k[0] if isinstance(k, Polinom) else k
        isaret = "-" if k < 0 else "+"
        kat = "" if abs(k) == 1 else L(abs(k))
        return f"R_{{{i+1}}} \\to R_{{{i+1}}} {isaret} {kat}R_{{{j+1}}}"
    _, i, j, c, k = islem
    return f"R_{{{i+1}}} \\to {par(c)}R_{{{i+1}}} + {par(k)}R_{{{j+1}}}"


def ucgen_goster(M, ad=r"\lambda I - A"):
    """Köşegenin altını elementer satır işlemleriyle sıfırlar, determinantı köşegenden okur."""
    U, adimlar, bolen = ust_ucgene_indir(M)
    yaz("**Elementer satır işlemleriyle** köşegenin altını sıfırlıyoruz (üst üçgen matris). "
        "Üst üçgen matrisin determinantı = köşegendeki elemanların çarpımı.")
    formul(f"\\det({ad}) = " + vmat(M))
    for ops, Mi in adimlar:
        formul(r"\xrightarrow{\;" + renkli(r",\;\; ".join(islem_yazi(o) for o in ops), "islem") + r"\;}\;" + vmat(Mi))
    kose_yazi = r"\,".join(par(U[i, i]) for i in range(U.satir_sayisi))
    sonuc = M.det()
    degisim = sum(1 for ops, _ in adimlar for o in ops if o[0] == "degistir")
    carpanlar = [o[3] for ops, _ in adimlar for o in ops if o[0] == "carp_ekle"]
    isaret = "-" if degisim % 2 else ""
    if degisim:
        yaz(f"{degisim} kez satır değiştirdik → işaret {'değişti' if degisim % 2 else 'aynı kaldı'}.")
    if carpanlar:
        yaz("Bazı satırları pivotla çarptık → determinant o kadar büyüdü; sonda bu çarpanlara bölüyoruz.")
        payda = r"\,".join(par(c) for c in carpanlar)
        formul(f"\\det({ad}) = {isaret}\\dfrac{{{kose_yazi}}}{{{payda}}} = {L(sonuc)}")
    else:
        formul(f"\\det({ad}) = {isaret}{kose_yazi} = {L(sonuc)}")
    return sonuc


def carpanlari(p):
    """p = (λ - r₁)^m₁ ... · kalan  biçimi için (kökler, kalan) döndürür."""
    kokler, _ = rasyonel_kokler(p)
    urun = Polinom([1])
    for r, m in kokler.items():
        urun = urun * Polinom([-r, 1]) ** m
    return kokler, bol(p, urun)[0]


def karakteristik_goster(A):
    """det(λI - A) hesabını açık şekilde gösterir, polinomu döndürür."""
    n = A.satir_sayisi
    M = karakteristik_matris(A)
    p = M.det()
    formul(r"\lambda I - A = " + L(M))
    if not (n == 3 and _ortak_carpan_goster(M)):        # 3x3'te önce tahtadaki ortak çarpan yöntemi
        ucgen_goster(M)
    kokler, kalan = carpanlari(p)
    formul("= " + L(p) + " = " + carpanli_yazi(kokler, kalan))
    return p


# =============================================================================
# ADIM 2: ÖZDEĞERLER (karakteristik polinomun kökleri)
# =============================================================================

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
        formul(r",\qquad ".join(denk))
    yaz("Serbest değişken(ler): " + ", ".join(f"${xs[f]}$" for f in serbest)
        + f"  →  {len(serbest)} bağımsız özvektör.")
    genel = Matris.vektor([dogrusal_yazi([v[r] for v in temel], [xs[f] for f in serbest]) for r in range(n)])
    formul("X = " + L(Matris.vektor(xs)) + " = " + L(genel) + " = "
           + " + ".join(f"{xs[f]}{L(v)}" for f, v in zip(serbest, temel)))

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
    Pinv = ters(Pint)                                # [P | I] → [I | P⁻¹]
    formul("P^{-1} = " + L(Pinv))
    sagla(Pint * Pinv == Matris.birim(n), "$P P^{-1} = I$.")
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
    return eAt
