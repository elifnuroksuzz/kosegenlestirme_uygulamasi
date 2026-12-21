"""Deneme araçları: kendi matrisini / vektörlerini girip tüm adımları ve sağlamaları görürsün.
Bu fonksiyonlar "Algoritma ve kod" sayfasının sekmelerinden çağrılır."""

import hashlib

import streamlit as st

from cekirdek.giris import matris_oku, satir_bol, vektorler_oku
from cekirdek.kosegenlestirme import (
    carpanlari, gram_schmidt_goster, karakteristik_polinom, kosegenlestir, normalize_goster, ozet_goster,
)
from cekirdek.matris import Matris
from cekirdek.satir_indirgeme import rank, satir_indirge, sifir_uzayi
from cekirdek.sunum import adim_adim, sayfa_basligi
from cekirdek.uygulamalar import cayley_hamilton_goster, kuvvet_goster, ode_goster
from cekirdek.yardimci import (
    L, baslik, birim_matris_yazi, formul, ic_carpim, par, sagla, tam_sayili, yaz,
)

HAZIR = {
    "Soru 1 matrisi (6.2/6c)": "4 -12 -3\n1 -3 -1\n1 -4 0",
    "Derste: Örnek 6.2.1 (S)": "2 -1 -1\n-1 2 -1\n-1 -1 2",
    "Derste: hocanın simetrik matrisi": "1 -2 2\n-2 1 2\n2 2 1",
    "Derste: [-11 -5 -3; 12 7 2; 12 5 4]": "-11 -5 -3\n12 7 2\n12 5 4",
    "Derste: 6.2/1(b)": "0 2 2\n2 0 2\n2 2 0",
    "6.2/1(d)": "4 3 3\n0 -2 0\n-6 -3 -5",
    "6.2/1(e) (4x4)": "1 2 0 0\n2 1 0 0\n0 0 1 2\n0 0 2 1",
    "6.2/8 (Soru 8)": "-2 1 1\n1 -2 1\n1 1 -2",
    "6.1/9 (Cayley-Hamilton)": "4 2 -1\n2 1 -2\n3 2 0",
    "Boş (kendin yaz)": "",
}


def goster():
    """Eski 'Kendin dene' sayfası (artık araçlar 'Algoritma ve kod' sayfasının sekmelerinde)."""
    sayfa_basligi("Kendin dene", "Kendi matrisini ya da vektörlerini yaz; adımlar ve sağlamalar aynı şekilde hesaplanır.")
    yaz(GIRIS_NOTU)
    sek = st.tabs(["Kendi matrisin", "Vektörlerle dene (Gram-Schmidt)", "Özvektör mü?", "Teorem 6.2.1 ispatı"])
    for sekme, fonk in zip(sek, [kendi_matris_dene, vektor_dene, ozvektor_mu_dene, teorem_dene]):
        with sekme:
            fonk()


GIRIS_NOTU = ("Sayıları boşluk ya da virgülle ayır, her satırı alt satıra yaz. "
              "Tam sayı, kesir (`1/2`) ve ondalık (`0.5`) yazılabilir.")


def kendi_matris_dene():
    """Kendi matrisin: tüm köşegenleştirme adım adım."""
    c1, c2 = st.columns([1, 2])
    with c1:
        hazir = st.selectbox("Hazır matris yükle", list(HAZIR), key="isp_hazir")
        metin = st.text_area("Matris A", HAZIR[hazir], height=120, key=f"mA_{hazir}")
        ode = st.checkbox("X' = AX sistemini de çöz", key="isp_ode")
        x0 = st.text_input("X(0) (isteğe bağlı, ör. 1 1 1)", "", key="isp_x0") if ode else ""
        kuv = st.checkbox("Aᵏ formülünü bul", key="isp_kuv")
        ch = st.checkbox("Cayley-Hamilton ile A⁻¹", key="isp_ch")
    with c2:
        try:
            A = matris_oku(metin)
            X0 = Matris.vektor(satir_bol(x0)) if (ode and x0.strip()) else None
            if X0 is not None and X0.satir_sayisi != A.satir_sayisi:
                raise ValueError("X(0) boyutu matrisle uyuşmuyor.")
        except Exception as e:  # kullanıcı girişi hatalarını göster
            st.error(f"Giriş okunamadı: {e}")
        else:
            formul("A = " + L(A))

            def coz():
                if ch:
                    cayley_hamilton_goster(A)
                r = kosegenlestir(A)
                if r and r.get("kosegen"):
                    if ode:
                        ode_goster(A, r, X0)
                    if kuv:
                        kuvvet_goster(A, r)
                    ozet_goster(r)

            anahtar = "isp_" + hashlib.md5(f"{metin}|{ode}|{x0}|{kuv}|{ch}".encode()).hexdigest()[:10]
            adim_adim(anahtar, coz)


def vektor_dene():
    """Vektörlerle Gram-Schmidt denemesi."""
    c1, c2 = st.columns([1, 2])
    with c1:
        metin = st.text_area("Vektörler (her satır bir vektör)", "1 1 1\n-1 0 1\n0 -1 1", height=120, key="isp_vek",
                             help="Varsayılan: kitaptaki Örnek 6.2.1'in özvektörleri")
    with c2:
        try:
            vs = vektorler_oku(metin)
            n = len(vs)
            isim = list(range(1, n + 1))
            formul(r",\quad ".join(f"P_{{{i}}} = {L(v)}" for i, v in zip(isim, vs)))
            M = Matris.sutunlardan(vs)
            rk = rank(M)
            bag = rk == n
            sagla(bag, f"rank$[P_1 \\cdots P_{n}] = {rk}$ → vektörler lineer "
                  + ("bağımsız." if bag else "**bağımlı**, Gram-Schmidt sıfır vektör üretir."))
            baslik("İç çarpımlar")
            for i in range(n):
                for j in range(i + 1, n):
                    d, yazi = ic_carpim(vs[i], vs[j])
                    formul(f"\\langle P_{{{i+1}}}, P_{{{j+1}}}\\rangle = {yazi} = {L(d)}"
                           + (r"\;\;(\text{dik})" if d == 0 else r"\;\;(\text{dik değil})"))
            if bag:
                baslik("Gram-Schmidt")
                Q = gram_schmidt_goster(vs, isim)
                for i in range(n):
                    for j in range(i + 1, n):
                        d, yazi = ic_carpim(Q[i], Q[j])
                        formul(f"\\langle Q_{{{i+1}}}, Q_{{{j+1}}}\\rangle = {yazi} = {L(d)}")
                sagla(all(ic_carpim(Q[i], Q[j])[0] == 0 for i in range(n) for j in range(i + 1, n)),
                      "Tüm $Q_i$'ler birbirine dik.")
                baslik("Birim yapma")
                U, normlar = normalize_goster(Q, isim)
                Qm = Matris.sutunlardan(U)
                QtQ = Qm.T * Qm
                formul("Q = " + birim_matris_yazi(Q, normlar) + r",\qquad Q^TQ = " + L(QtQ))
                if Qm.kare_mi():
                    sagla(QtQ == Matris.birim(n), "$Q^TQ = I$ → Q ortogonal matris.")
                else:
                    sagla(QtQ == Matris.birim(n), "$Q^TQ = I$ → sütunlar ortonormal.")
        except Exception as e:
            st.error(f"Giriş okunamadı: {e}")


def ozvektor_mu_dene():
    """Bir vektörün özvektör olup olmadığını kontrol eder."""
    c1, c2 = st.columns([1, 2])
    with c1:
        metin = st.text_area("Matris A", "4 -12 -3\n1 -3 -1\n1 -4 0", height=120, key="isp_ozmu_A")
        vmetin = st.text_input("Vektör v", "3 1 1", key="isp_ozmu_v")
    with c2:
        try:
            A = matris_oku(metin)
            v = Matris.vektor(satir_bol(vmetin))
            if v.satir_sayisi != A.satir_sayisi:
                raise ValueError("Vektör boyutu matrisle uyuşmuyor.")
            if all(x == 0 for x in v):
                raise ValueError("Sıfır vektör özvektör olamaz.")
            Av = A * v
            formul("Av = " + L(A) + L(v) + " = " + L(Av))
            i0 = next(i for i in range(v.satir_sayisi) if v[i] != 0)
            l = Av[i0] / v[i0]               # Av = λv ise λ = (Av)ᵢ / vᵢ
            if (Av - v * l).tum_sifir_mi():
                sagla(True, f"$Av = {L(l)}\\cdot v$ → v bir özvektör, özdeğeri $\\lambda = {L(l)}$.")
            else:
                st.error("Av, v'nin bir katı değil → v özvektör **değil**.")
        except Exception as e:
            st.error(f"Giriş okunamadı: {e}")


def teorem_dene():
    """Teorem 6.2.1 (simetrik matriste özvektörler diktir) ispatı ve sayısal kontrolü."""
    yaz(r"""
**İddia:** S simetrik, $SP_1 = \lambda_1P_1$, $SP_2 = \lambda_2P_2$ ve $\lambda_1 \ne \lambda_2$ ise $P_1^TP_2 = 0$.

**İspat:** $P_1^TSP_2$ sayısını iki yoldan hesaplayalım.
- Sağdan: $P_1^T(SP_2) = P_1^T(\lambda_2P_2) = \lambda_2\,P_1^TP_2$
- Soldan: $P_1^TSP_2 = P_1^TS^TP_2 = (SP_1)^TP_2 = \lambda_1\,P_1^TP_2$ $\quad(S = S^T$ burada kullanıldı$)$

İkisi eşit olduğundan $(\lambda_2 - \lambda_1)P_1^TP_2 = 0$; $\lambda_1 \ne \lambda_2$ olduğu için $P_1^TP_2 = 0$. $\blacksquare$

Aşağıda kendi matrisinle bu zinciri sayılarla kontrol edebilirsin. Simetrik olmayan bir matris girersen
"soldan" hesabın neden tutmadığını görürsün.
""")
    c1, c2 = st.columns([1, 2])
    with c1:
        metin = st.text_area("Matris S", "3 2 4\n2 0 2\n4 2 3", height=120, key="isp_S")
    with c2:
        try:
            S = matris_oku(metin)
            sim = S == S.T
            formul("S = " + L(S) + r",\qquad S^T = " + L(S.T))
            yaz("S simetrik **mi**? " + ("Evet." if sim else "**Hayır.**"))
            # Rasyonel özdeğerler ve her birinin ilk özvektörü (kendi Gauss-Jordan'ımızla)
            ev = []
            kokler, _ = carpanlari(karakteristik_polinom(S))
            for val in sorted(kokler):
                R, piv, _ = satir_indirge(Matris.birim(S.satir_sayisi) * val - S)
                temel, _ = sifir_uzayi(R, piv)
                ev.append((val, tam_sayili(temel[0])[0]))
            if len(ev) < 2:
                st.warning("Kapalı formda en az iki farklı reel özdeğer bulunamadı.")
            else:
                (l1, P1), (l2, P2) = ev[0], ev[1]
                formul(f"\\lambda_1 = {L(l1)},\\; P_1 = {L(P1)},\\qquad \\lambda_2 = {L(l2)},\\; P_2 = {L(P2)}")
                orta = (P1.T * S * P2)[0, 0]
                sag_y = l2 * (P1.T * P2)[0, 0]
                sol_y = ((S.T * P1).T * P2)[0, 0]
                formul(f"P_1^TSP_2 = {L(orta)}")
                formul(f"\\lambda_2 P_1^TP_2 = {L(l2)}\\cdot{par((P1.T * P2)[0, 0])} = {L(sag_y)}")
                formul(f"(S^TP_1)^TP_2 = {L(sol_y)},\\qquad \\lambda_1 P_1^TP_2 = {L(l1)}\\cdot{par((P1.T * P2)[0, 0])} = {L(l1 * (P1.T * P2)[0, 0])}")
                d = (P1.T * P2)[0, 0]
                if sim:
                    sagla(d == 0, f"$(\\lambda_2 - \\lambda_1)P_1^TP_2 = {par(l2 - l1)}\\cdot{par(d)} = 0$ ve "
                          f"$\\lambda_1 \\ne \\lambda_2$ → $P_1^TP_2 = {L(d)}$, özvektörler dik.")
                else:
                    st.warning(f"S simetrik değil: $(S^TP_1)^TP_2 \\ne (SP_1)^TP_2$ olabildiği için zincir kopuyor. "
                               f"Burada $P_1^TP_2 = {L(d)}$" + (" ≠ 0, özvektörler dik değil." if d != 0 else "."))
        except Exception as e:
            st.error(f"Giriş okunamadı: {e}")
