# Köşegenleştirme ve Uygulamaları

Mühendislik Matematiği 2 · Cemal Koç, *Basic Linear Algebra*, Bölüm 6

## Çalıştırma

**En kolay yol:** `BASLAT.bat` dosyasına çift tıkla.

**VS Code ile:**
1. `File → Open Folder` ile **bu klasörü** (`kosegenlestirme_uygulamasi`) aç.
2. Terminal (`Ctrl + ö`) içinde bir kez: `python -m pip install -r requirements.txt`
3. `app.py` dosyasını açıp ▶ düğmesine bas ya da `F5`.
   Ya da terminalde: `python -m streamlit run app.py`

Tarayıcıda `http://localhost:8501` açılır. Kapatmak için terminalde `Ctrl + C`.

## Klasör yapısı

```
app.py                  ana menü
cekirdek/               matematik motoru
  yardimci.py           semboller, LaTeX, sağlama kutuları, iç çarpım, norm
  giris.py              matris / vektör okuma
  satir_indirgeme.py    Gauss-Jordan (satır işlemleri kayıtlı)
  kosegenlestirme.py    özdeğer, özvektör, Gram-Schmidt, Q / P, sağlamalar
  uygulamalar.py        X' = AX, A^k, Cayley-Hamilton, kuadrik
sorular/                her soru ayrı dosya (coz() + BILGI)
  soru1_homojen_sistem.py   6.2/6(c) - ANA SORU
  soru2_ucuncu_mertebe.py   y''' - 2y'' - y' + 2y = 0
  soru3_gram_schmidt.py     simetrik, çift katlı özdeğer
  soru4_kuadrik.py          6.2/5(a) elipsoid
  soru5_kuvvet.py           6.1/8(b) + A^k
  soru6_parametre.py        6.1/5 parametreli matris
sayfalar/               konu.py, cozumlu_sorular.py, ispat.py
cekirdek/sunum.py       tasarım (tahta + defter), adım adım gezinme
static/                 yazı tipleri (Caveat, Atkinson Hyperlegible Next) — internetsiz çalışır
.streamlit/config.toml  açık tema, yazı tiplerinin sunulması
```

Yeni soru eklemek için `sorular/` içine aynı kalıpta bir dosya yaz ve `sorular/__init__.py` listesine ekle.
