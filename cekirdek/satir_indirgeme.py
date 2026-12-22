"""GAUSS-JORDAN SATIR İNDİRGEMESİ ve ona dayanan işlemler.

Tek bir algoritma üç işi görür:
  1. satir_indirge  → indirgenmiş satır eşelon form (her adımın satır işlemleri kaydedilir)
  2. sifir_uzayi    → (λI - A)X = 0 sisteminin çözümleri = özvektörler
  3. rank, ters     → bağımsızlık kontrolü ve P⁻¹ (aynı indirgeme [A | I] üzerinde)

Elemanlar Fraction olduğu için bölmelerde yuvarlama hatası yoktur.
"""

from fractions import Fraction

from cekirdek.latex import L, sayi_yazi
from cekirdek.matris import Matris


# Ne işe yarar: Ekran için: satır işlemindeki katsayıyı yazar (1 ise yazmaz).
def _katsayi(c):
    """Satır işlemi yazısındaki katsayı: 1 → '', 3 → '3', 1/2 → '\\frac{1}{2}'"""
    return "" if c == 1 else sayi_yazi(c, buyuk=False)


# =============================================================================
# 1. GAUSS-JORDAN (adımları kaydederek)
#    Her sütunda:
#      a) pivot seç (önce 1 ya da -1 olanı tercih et),
#      b) gerekirse satır değiştir,
#      c) pivot satırını pivota bölerek pivotu 1 yap,
#      d) o sütundaki diğer tüm elemanları sıfırla:  Rᵢ → Rᵢ - f·Rₚ
# =============================================================================

# Ne işe yarar: Gauss-Jordan: satır işlemleriyle matrisi indirger, her işlemi kaydeder.
def satir_indirge(M):
    """Dönüş: (indirgenmiş matris, pivot sütunları, [([tek işlem], o andaki matris), ...])
    Her satır işlemi ayrı bir adım olarak kaydedilir."""
    M = M.kopya()
    satir, sutun = M.satir_sayisi, M.sutun_sayisi
    adimlar, pivotlar = [], []
    r = 0                                            # sıradaki pivot satırı
    for c in range(sutun):
        if r >= satir:
            break
        adaylar = [i for i in range(r, satir) if M[i, c] != 0]
        if not adaylar:                              # bu sütunda pivot yok → serbest değişken
            continue

        # a) pivot seçimi: 1, yoksa -1, yoksa ilk sıfırdan farklı eleman
        p = next((i for i in adaylar if M[i, c] == 1), None)
        if p is None:
            p = next((i for i in adaylar if M[i, c] == -1), adaylar[0])
        # b) satır değiştirme
        if p != r:
            M.satir_degistir(r, p)
            adimlar.append(([f"R_{{{r+1}}} \\leftrightarrow R_{{{p+1}}}"], M.kopya()))

        # c) pivotu 1 yap
        piv = M[r, c]
        if piv != 1:
            carpan = 1 / piv
            M.satir_koy(r, [x * carpan for x in M.satir_al(r)])
            if carpan == -1:
                adimlar.append(([f"R_{{{r+1}}} \\to -R_{{{r+1}}}"], M.kopya()))
            else:
                adimlar.append(([f"R_{{{r+1}}} \\to {L(carpan)}\\,R_{{{r+1}}}"], M.kopya()))

        # d) sütunun geri kalanını sıfırla
        for i in range(satir):
            if i == r:
                continue
            f = M[i, c]
            if f != 0:
                M.satir_koy(i, [a - f * b for a, b in zip(M.satir_al(i), M.satir_al(r))])
                if f < 0:
                    islem = f"R_{{{i+1}}} \\to R_{{{i+1}}} + {_katsayi(-f)}R_{{{r+1}}}"
                else:
                    islem = f"R_{{{i+1}}} \\to R_{{{i+1}}} - {_katsayi(f)}R_{{{r+1}}}"
                adimlar.append(([islem], M.kopya()))
        pivotlar.append(c)
        r += 1
    return M, pivotlar, adimlar


# =============================================================================
# 2. SIFIR UZAYI:  MX = 0 sisteminin temel çözümleri
#    Pivot olmayan sütunlar serbest değişkendir. Her serbest değişkene sırayla 1,
#    diğerlerine 0 verilir; pivot değişkenler indirgenmiş satırlardan okunur:
#    x_pivot = - Σ R[i, serbest] · x_serbest
# =============================================================================

# Ne işe yarar: MX = 0 sisteminin çözümlerini (özvektörleri) verir: serbest değişkenlere 1 verir.
def sifir_uzayi(R, pivotlar):
    """İndirgenmiş R matrisinden temel vektörleri ve serbest sütunları döndürür."""
    n = R.sutun_sayisi
    serbest = [j for j in range(n) if j not in pivotlar]
    temel = []
    for f in serbest:
        v = [Fraction(0)] * n
        v[f] = Fraction(1)
        for i, pj in enumerate(pivotlar):
            v[pj] = -R[i, f]
        temel.append(Matris.vektor(v))
    return temel, serbest


# =============================================================================
# 3. RANK VE TERS MATRİS
# =============================================================================

# Ne işe yarar: Rank: bağımsız satır sayısı (pivot sayısı).
def rank(M):
    """Pivot sayısı = bağımsız satır (sütun) sayısı."""
    return len(satir_indirge(M)[1])


# Ne işe yarar: Ters matris: [A | I] → Gauss-Jordan → [I | A⁻¹].
def ters(M):
    """[A | I] → Gauss-Jordan → [I | A⁻¹]. A tersinir değilse None."""
    n = M.satir_sayisi
    I = Matris.birim(n)
    genis = Matris([M.satir_al(i) + I.satir_al(i) for i in range(n)])
    R, pivotlar, _ = satir_indirge(genis)
    if pivotlar[:n] != list(range(n)):              # sol taraf I olmadı → tersi yok
        return None
    return Matris([R.satir_al(i)[n:] for i in range(n)])

