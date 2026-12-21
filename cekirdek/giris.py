"""Kullanıcının yazdığı matris ve vektörleri okur (kesir, sqrt(2), √2 desteklenir)."""

import sympy as sp
from sympy.parsing.sympy_parser import (
    convert_xor,
    implicit_multiplication_application,
    parse_expr,
    standard_transformations,
)

DONUSUMLER = standard_transformations + (implicit_multiplication_application, convert_xor)


def sayi_oku(s):
    s = s.strip().replace("√", "sqrt").replace("−", "-")
    x = parse_expr(s, transformations=DONUSUMLER)
    if x.has(sp.Float):
        x = sp.nsimplify(x)
    if x.free_symbols:
        raise ValueError(f"'{s}' bir sayı değil")
    return x


def satir_bol(satir):
    satir = satir.strip().strip("[]")
    parcalar = satir.split(",") if "," in satir else satir.split()
    return [sayi_oku(p) for p in parcalar if p.strip()]


def matris_oku(metin, kare=True):
    satirlar = [s for s in metin.replace(";", "\n").splitlines() if s.strip()]
    if not satirlar:
        raise ValueError("Matris boş.")
    veriler = [satir_bol(s) for s in satirlar]
    if len({len(v) for v in veriler}) != 1:
        raise ValueError("Satırların eleman sayıları eşit değil.")
    M = sp.Matrix(veriler)
    if kare and M.rows != M.cols:
        raise ValueError(f"Kare matris girilmeli ({M.rows}x{M.cols} girildi).")
    return M


def vektorler_oku(metin):
    satirlar = [s for s in metin.replace(";", "\n").splitlines() if s.strip()]
    vs = [sp.Matrix(satir_bol(s)) for s in satirlar]
    if len({v.rows for v in vs}) != 1:
        raise ValueError("Vektörlerin boyutları eşit değil.")
    return vs
