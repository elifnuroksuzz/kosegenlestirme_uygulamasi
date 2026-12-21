"""Gauss-Jordan satır indirgemesi; her adımda yapılan satır işlemlerini kaydeder."""

from cekirdek.yardimci import L, par, sade, sadeM

def _katsayi(c):
    return "" if c == 1 else (par(c) if c.is_Add else L(c))


def satir_indirge(M):
    """Gauss-Jordan indirgemesi. Her pivot için yapılan satır işlemlerini kaydeder.
    Dönüş: (indirgenmiş matris, pivot sütunları, [(işlemler, matris), ...])"""
    M = sadeM(M)
    satir, sutun = M.shape
    adimlar, pivotlar = [], []
    r = 0
    for c in range(sutun):
        if r >= satir:
            break
        adaylar = [i for i in range(r, satir) if sade(M[i, c]) != 0]
        if not adaylar:
            continue
        # Tahtadaki gibi: pivotu 1 (ya da -1) olan satırı öne al, kesirle başlama
        p = next((i for i in adaylar if M[i, c] == 1), None)
        if p is None:
            p = next((i for i in adaylar if M[i, c] == -1), adaylar[0])
        islemler = []
        if p != r:
            M.row_swap(r, p)
            islemler.append(f"R_{{{r+1}}} \\leftrightarrow R_{{{p+1}}}")
        piv = M[r, c]
        if piv != 1:
            carpan = sade(1 / piv)
            M[r, :] = (M[r, :] * carpan).applyfunc(sade)
            if carpan == -1:
                islemler.append(f"R_{{{r+1}}} \\to -R_{{{r+1}}}")
            else:
                islemler.append(f"R_{{{r+1}}} \\to {L(carpan)}\\,R_{{{r+1}}}")
        for i in range(satir):
            if i == r:
                continue
            f = sade(M[i, c])
            if f != 0:
                M[i, :] = (M[i, :] - f * M[r, :]).applyfunc(sade)
                if f.could_extract_minus_sign():
                    islemler.append(f"R_{{{i+1}}} \\to R_{{{i+1}}} + {_katsayi(-f)}R_{{{r+1}}}")
                else:
                    islemler.append(f"R_{{{i+1}}} \\to R_{{{i+1}}} - {_katsayi(f)}R_{{{r+1}}}")
        if islemler:
            adimlar.append((islemler, M.copy()))
        pivotlar.append(c)
        r += 1
    return M, pivotlar, adimlar
