"""Çözümlü soru bankası. Her soru ayrı bir dosyada: coz() fonksiyonu + BILGI sözlüğü.
Yeni soru eklemek için aynı kalıpta bir dosya yazıp aşağıdaki listeye ekle."""

from sorular import (
    soru1_homojen_sistem,
    soru2_ucuncu_mertebe,
    soru3_gram_schmidt,
    soru4_kuadrik,
    soru5_kuvvet,
    soru6_parametre,
)

SORULAR = [m.BILGI for m in (
    soru1_homojen_sistem,
    soru2_ucuncu_mertebe,
    soru3_gram_schmidt,
    soru4_kuadrik,
    soru5_kuvvet,
    soru6_parametre,

)]
