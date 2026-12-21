"""1. bölüm: konu anlatımı."""

from contextlib import nullcontext

import streamlit as st

from cekirdek.sunum import sayfa_basligi
from cekirdek.yardimci import yaz


def bolum(ad):
    """Defter sayfasında el yazısı bölüm başlığı."""
    st.markdown(f'<div class="defter-baslik">{ad}</div>', unsafe_allow_html=True)
    return nullcontext()


def goster():
    sayfa_basligi("Köşegenleştirme",
                  "Bir matrisi, kendi özvektörlerinden kurulan eksenlere geçerek köşegen hâle getirmek. "
                  "Kitap: Cemal Koç, Basic Linear Algebra, Bölüm 6.")
    with st.container(key="kapak_formul"):
        st.latex(r"\Huge P^{-1}AP = D")
    with st.container(border=True, key="defter"):
        _icerik()


def _icerik():
    with bolum("1. Özdeğer ve özvektör"):
        yaz(r"""
Bir $n\times n$ matris $A$ için sıfırdan farklı bir $X$ vektörü ve bir $\lambda$ sayısı
$$AX = \lambda X$$
eşitliğini sağlıyorsa $\lambda$ **özdeğer**, $X$ ona ait **özvektör**dür. Geometrik anlamı: A, X'in yönünü değiştirmez, sadece $\lambda$ katı kadar uzatır/kısaltır.

$AX = \lambda X \iff (\lambda I - A)X = 0$. Bu homojen sistemin sıfırdan farklı çözümü olması için katsayı matrisi tersinir olmamalı:
$$\Delta_A(\lambda) = \det(\lambda I - A) = 0 \qquad (\text{karakteristik denklem})$$

**Yöntem:**
1. $\det(\lambda I - A) = 0$ denkleminin kökleri özdeğerlerdir.
2. Her $\lambda$ için $(\lambda I - A)X = 0$ sistemi **satır işlemleriyle** çözülür.
3. Serbest değişkene 1 verilir (birden fazla serbest değişken varsa sırayla biri 1 diğerleri 0) → temel özvektörler.
""")

    with bolum("2. Köşegenleştirme"):
        yaz(r"""
$A$'nın $n$ tane lineer bağımsız özvektörü $P_1, \dots, P_n$ varsa bunları sütun yapan $P = [P_1\; P_2\; \cdots\; P_n]$ tersinirdir ve
$$P^{-1}AP = D = \begin{bmatrix}\lambda_1 & & \\ & \ddots & \\ & & \lambda_n\end{bmatrix}$$
Neden? $AP = [AP_1 \cdots AP_n] = [\lambda_1P_1 \cdots \lambda_nP_n] = PD$, iki taraf soldan $P^{-1}$ ile çarpılır.

**D'nin sırası:** D'yi bulmak için çarpım yapmaya gerek yok. Köşegene özdeğerler, P'nin sütunlarına koyduğun özvektörlerle **aynı sırada** yazılır.

**Ne zaman köşegenleşir?**
- **Cebirsel katlılık:** özdeğerin karakteristik polinomda kaç kez kök olduğu.
- **Geometrik katlılık:** o özdeğerin verdiği bağımsız özvektör sayısı ($= n - \text{rank}(\lambda I - A)$ = serbest değişken sayısı).
- A köşegenleşir $\iff$ **her özdeğer için geometrik = cebirsel**.
- $n$ farklı özdeğer varsa köşegenleşme garantidir (farklı özdeğerlerin özvektörleri bağımsızdır).
- Tek katlı özdeğer bir **doğru** (1 boyut), çift katlı ve geometrik katlılığı 2 olan özdeğer bir **düzlem** (2 boyut) belirtir.
""")

    with bolum("3. Sağlamalar"):
        yaz(r"""
| Sağlama | Formül |
|:--|:--|
| İz (köşegen toplamı) | $\mathrm{iz}(A) = a_{11} + \dots + a_{nn} = \lambda_1 + \dots + \lambda_n$ |
| Determinant | $\det A = \lambda_1 \lambda_2 \cdots \lambda_n$ (0 özdeğer varsa A tersinir değil) |
| Özvektör | $AP_i = \lambda_i P_i$ |
| Köşegenleştirme | $P^{-1}AP = D$ ya da $AP = PD$ |
| Diklik (simetrik) | $\langle Q_i, Q_j\rangle = 0$, $\; Q^TQ = I$ |
""")

    with bolum("4. Reel simetrik matrisler ($S = S^T$)"):
        yaz(r"""
**Teorem 6.2.1:** Reel simetrik matrisin (a) tüm özdeğerleri reeldir, (b) **farklı** özdeğerlere ait özvektörleri **diktir**.

*(b)'nin ispat fikri:* $SP_1 = \lambda_1P_1$, $SP_2 = \lambda_2P_2$ olsun.
$$P_1^TSP_2 = \lambda_2 P_1^TP_2 \quad\text{ve}\quad P_1^TSP_2 = (S^TP_1)^TP_2 = (SP_1)^TP_2 = \lambda_1P_1^TP_2$$
Çıkarınca $(\lambda_2 - \lambda_1)P_1^TP_2 = 0$. $\lambda_1 \ne \lambda_2$ ise $P_1^TP_2 = 0$, yani dik. ($S^T = S$ kullanıldı; simetri yoksa bu adım çalışmaz.)

**Ortogonal matris:** $Q^TQ = I$, yani $Q^{-1} = Q^T$. Sütunları hem dik hem birim uzunlukta (**ortonormal**).

**Teorem 6.2.2:** Her reel simetrik S için $Q^TSQ = D$ olacak şekilde ortogonal bir Q **her zaman** vardır. Ters almaya gerek kalmaz, sadece transpoz.

**Yöntem (Özet 6.2):**
1. Özdeğerleri bul.
2. Her özdeğerin özvektörlerini bul.
3. **Aynı** özdeğerden gelen özvektörleri Gram-Schmidt ile dikleştir (farklı özdeğerlerinkiler zaten dik).
4. Hepsini birim yap, Q'nun sütunlarına yerleştir.
""")

    with bolum("5. Gram-Schmidt ve birim vektör"):
        yaz(r"""
Bağımsız $P_1, P_2, P_3$ vektörlerinden dik $Q_1, Q_2, Q_3$ elde etme:
$$Q_1 = P_1,\qquad Q_2 = P_2 - \frac{\langle P_2, Q_1\rangle}{\langle Q_1, Q_1\rangle}Q_1,\qquad
Q_3 = P_3 - \frac{\langle P_3, Q_1\rangle}{\langle Q_1, Q_1\rangle}Q_1 - \frac{\langle P_3, Q_2\rangle}{\langle Q_2, Q_2\rangle}Q_2$$
Fikir: $P_2$'den, $Q_1$ üzerindeki **izdüşümünü** çıkarırsak geriye $Q_1$'e dik kısım kalır.
Aynı özdeğerin özvektörlerinin her doğrusal birleşimi yine özvektör olduğu için $Q_i$'ler hâlâ özvektördür.

**Birim yapma (normalizasyon):** $u = \dfrac{Q}{\|Q\|}$, $\;\|Q\| = \sqrt{q_1^2 + q_2^2 + q_3^2}$.
Kesirle uğraşmamak için vektörü önce tam sayılı yapıp sonra normalize edebilirsin (yön değişmez).
""")

    with bolum("6. Uygulamalar"):
        yaz(r"""
**Kuvvet:** $A = PDP^{-1} \Rightarrow A^k = PD^kP^{-1}$, $\;D^k = \mathrm{diag}(\lambda_1^k, \dots, \lambda_n^k)$.

**Matris üsteli:** $e^{At} = Pe^{Dt}P^{-1}$, $\;e^{Dt} = \mathrm{diag}(e^{\lambda_1t}, \dots, e^{\lambda_nt})$. (Simetrikte $e^{At} = Qe^{Dt}Q^T$.)

**Homojen lineer diferansiyel denklem sistemi** $X' = AX$:
1. $X = PY$ değişken değiştirmesi: $PY' = APY \Rightarrow Y' = P^{-1}AP\,Y = DY$.
2. D köşegen olduğundan denklemler ayrılır: $y_i' = \lambda_iy_i \Rightarrow y_i = c_ie^{\lambda_it}$.
3. Geri dönüş: $X = PY = c_1e^{\lambda_1t}P_1 + c_2e^{\lambda_2t}P_2 + \dots + c_ne^{\lambda_nt}P_n$.
4. Başlangıç koşulu: $X(0) = PC \Rightarrow C = P^{-1}X(0)$. Eşdeğer olarak $X(t) = e^{At}X(0)$.

**Yüksek mertebeli denklem:** $y''' + a y'' + b y' + c y = 0$ için $x_1 = y,\, x_2 = y',\, x_3 = y''$ alınarak $X' = AX$ sistemine çevrilir.

**Kuadratik formlar:** $X^TAX = b$ denkleminde $X = QY$ döndürmesi çapraz terimleri yok eder: $\lambda_1y_1^2 + \lambda_2y_2^2 + \lambda_3y_3^2 = b$.

**Cayley-Hamilton:** Her kare matris kendi karakteristik denklemini sağlar, $\Delta_A(A) = 0$. Örneğin $A^3 - 5A^2 + 7A - 3I = 0 \Rightarrow A(A^2 - 5A + 7I) = 3I \Rightarrow A^{-1} = \tfrac13(A^2 - 5A + 7I)$.
""")

    with bolum("7. Pratik ipuçları"):
        yaz(r"""
- **Satır mı sütun mu?** $(\lambda I - A)X = 0$ sistemini çözerken **yalnızca satır işlemi** yapılır; sütun işlemi değişkenlerin yerini bozar.
  Determinant hesaplarken ise $\det A = \det A^T$ olduğu için satır ve sütun işlemleri serbestçe kullanılabilir (ortak çarpan çıkarmak için).
- **Üçgen matris:** determinantı köşegen elemanların çarpımıdır. Satır/sütun işlemleriyle sıfır üretip ortak çarpanı dışarı almak uzun açılımdan hızlıdır.
- **Eşelonda dur:** Özvektör için tam indirgemeye gerek yok, eşelon formda durup geriye yerine koyma yeterli.
- **Kontrol:** Her özvektörü $AP = \lambda P$ ile, özdeğerleri iz ve determinant ile kontrol et.
""")
