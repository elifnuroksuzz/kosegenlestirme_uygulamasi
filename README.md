# Köşegenleştirme ve Uygulamaları

Mühendislik Matematiği 2 · Cemal Koç, *Basic Linear Algebra*, Bölüm 6

**Hazır matematik kütüphanesi kullanılmaz.** Determinant, karakteristik polinom, özdeğer, özvektör,
Gauss-Jordan, ters matris, Gram-Schmidt ve bütün sağlamalar bu klasördeki kodla elle yazılmıştır.
Python'un kendi içinde gelen `fractions` (tam kesir aritmetiği) ve `math` (ebob, tam karekök)
modülleri dışında hesap için hiçbir şey kullanılmaz. Streamlit sadece ekranı (web arayüzünü) çizer.

## Çalıştırma

**En kolay yol (Windows):** `BASLAT.bat` dosyasına çift tıkla.

**Komutla (Windows, Mac, Linux):** bu klasörün içinde bir terminal aç ve:

```
python -m pip install -r requirements.txt
python -m streamlit run app.py
```

Tarayıcıda `http://localhost:8501` açılır. Kapatmak için terminalde `Ctrl + C`.

**VS Code ile:** `File → Open Folder` ile bu klasörü aç, terminalde (`Ctrl + ö`) yukarıdaki iki komutu çalıştır
ya da `app.py`'yi açıp ▶ düğmesine bas.

Gereken: Python 3.9 veya üstü (kurarken "Add Python to PATH" işaretli). İlk kurulumda internet gerekir.

## Algoritma ve kod sayfası

Uygulamadaki **"Algoritma ve kod"** sayfası kodu hiç açmadan anlatmak için yapıldı. 7 sekme var
(Genel bakış, Karakteristik polinom, Özdeğerler, Özvektörler, Simetrik mi?, Köşegenleştirme, Uygulamalar). Her sekmede: **fikir → formül → gerçek kod parçası → kısa açıklama → dene**.
Kod parçaları doğrudan dosyalardan okunur; kod değişirse sayfa da güncellenir. Genel bakış sekmesi koddaki
bütün import satırlarını tarayıp hangi kütüphanelerin kullanıldığını listeler.

## Kod nasıl okunur (anlatım sırası)

Matematik motoru `cekirdek/` klasöründe, en temelden en üste doğru:

| Sıra | Dosya | Ne yapar |
|:-:|---|---|
| 1 | `sayilar.py` | Kesir okuma, ebob/ekok, karekök ayırma (√12 = 2√3), `Kok` sınıfı (c·√m) |
| 2 | `polinom.py` | `Polinom` sınıfı, uzun bölme, ebob (Öklid), **rasyonel kök teoremi** ile özdeğer bulma |
| 3 | `matris.py` | `Matris` sınıfı: çarpım, transpoz, iz, **determinant: elementer satır işlemleriyle köşegenin altını sıfırlama (üst üçgen)** |
| 4 | `satir_indirgeme.py` | **Gauss-Jordan** (adımları kaydeder), sıfır uzayı (özvektörler), rank, ters matris |
| 5 | `ustel.py` | `UstelToplam`: Σ c·e^(λt) ve Σ c·λᵏ ifadeleri, türev |
| 6 | `kosegenlestirme.py` | **Ana algoritma**: Adım 1-7 ve tüm sağlamalar |
| 7 | `uygulamalar.py` | X' = AX, Aᵏ, Cayley-Hamilton, kuadrik |
| – | `latex.py`, `sunum.py`, `yardimci.py`, `giris.py` | Ekrana yazma, tasarım, küçük yardımcılar, giriş okuma |

Her dosyanın başında içindekiler listesi, her bölümün başında `# ====` ile ayrılmış başlık ve
kullanılan formül yazılıdır.

## Ana algoritma: `kosegenlestir(A)`

1. **Karakteristik polinom:** λI − A kurulur. Polinom açılmaz (λ³ çıkmaz): λ = r koyunca matris tekilse satır bağıntısı (ör. R₁ − 3R₂ = 0) λ'lı matriste uygulanır, satır (λ − r)'nin katı olur ve (λ − r) dışarı alınır; sabit satırla altı sıfırlanır. Sonuç doğrudan çarpanlarıyla çıkar: (λ + 1)(λ − 1)².
2. **Özdeğerler:** adaylar det A'nın bölenleri (rasyonel kök teoremi); det(rI − A) = 0 ise r özdeğer. Katlılık = (λ − r) kaç kez dışarı alındı.
   Sağlama: iz(A) = Σλ, det(A) = Πλ.
3. **Özvektörler:** her λ için (λI − A)X = 0 Gauss-Jordan ile çözülür. Sağlama: AP = λP.
4. **Köşegenleşir mi?** Her özdeğer için geometrik katlılık = cebirsel katlılık mı?
5. **Simetrikse:** iç çarpımlar → Gram-Schmidt → birim vektör → Q. Sağlama: QᵀQ = I, QᵀAQ = D.
   **Değilse:** P = [P₁ P₂ …], det P ≠ 0, P⁻¹ (Gauss-Jordan ile [P | I] → [I | P⁻¹]). Sağlama: P⁻¹AP = D.
   P⁻¹ adımları tek tek gösterilir; ayrıca A⁻¹ = P D⁻¹ P⁻¹ (D⁻¹: köşegende 1/λ).

## Klasör yapısı

```
app.py                  ana menü
cekirdek/               matematik motoru (yukarıdaki tablo)
sorular/                her çözümlü soru ayrı dosya (coz() + BILGI)
  soru1_homojen_sistem.py   6.2/6(c) - ANA SORU
  soru2_ucuncu_mertebe.py   y''' - 2y'' - y' + 2y = 0
  soru3_gram_schmidt.py     simetrik, çift katlı özdeğer
  soru4_kuadrik.py          6.2/5(a) elipsoid
  soru5_kuvvet.py           6.1/8(b) + A^k
  soru6_parametre.py        6.1/5 parametreli matris
sayfalar/               konu.py, cozumlu_sorular.py, algoritma.py (kod anlatımı + deneme), ispat.py (deneme araçları)
static/                 yazı tipleri (Caveat, Atkinson Hyperlegible Next) — internetsiz çalışır
.streamlit/config.toml  açık tema, yazı tiplerinin sunulması
```

## Sınırlar

- Adım adım çözüm, özdeğerlerin hepsi **rasyonel** (tam sayı ya da kesir) olduğunda gösterilir.
  Özdeğer √ ya da karmaşık sayı içeriyorsa değerleri gösterilir, adım adım çözüm yapılmaz.
- Matris girişinde tam sayı, kesir (`1/2`) ve ondalık (`0.5`) yazılabilir; `√` yazılamaz.

Yeni soru eklemek için `sorular/` içine aynı kalıpta bir dosya yaz ve `sorular/__init__.py` listesine ekle.
