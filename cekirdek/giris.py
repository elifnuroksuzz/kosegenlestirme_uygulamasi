"""GİRİŞ OKUMA: kullanıcının kutuya yazdığı matris ve vektörleri okur.

Kurallar: sayılar boşluk ya da virgülle ayrılır, her satır alt satıra (ya da ';' ile) yazılır.
Tam sayı (3), kesir (1/2) ve ondalık (0.5) yazılabilir. Ondalık sayı tam kesre çevrilir (0.5 → 1/2).
"""

from cekirdek.matris import Matris
from cekirdek.sayilar import sayi_oku


def satir_bol(satir):
    """'1 -2 3' ya da '1, -2, 3' → [1, -2, 3]"""
    satir = satir.strip().strip("[]")
    parcalar = satir.split(",") if "," in satir else satir.split()
    return [sayi_oku(p) for p in parcalar if p.strip()]


def _satirlar(metin):
    return [s for s in metin.replace(";", "\n").splitlines() if s.strip()]


def matris_oku(metin, kare=True):
    satirlar = _satirlar(metin)
    if not satirlar:
        raise ValueError("Matris boş.")
    veriler = [satir_bol(s) for s in satirlar]
    if len({len(v) for v in veriler}) != 1:
        raise ValueError("Satırların eleman sayıları eşit değil.")
    M = Matris(veriler)
    if kare and not M.kare_mi():
        raise ValueError(f"Kare matris girilmeli ({M.satir_sayisi}x{M.sutun_sayisi} girildi).")
    return M


def vektorler_oku(metin):
    vs = [Matris.vektor(satir_bol(s)) for s in _satirlar(metin)]
    if not vs:
        raise ValueError("Vektör girilmedi.")
    if len({v.satir_sayisi for v in vs}) != 1:
        raise ValueError("Vektörlerin boyutları eşit değil.")
    return vs
