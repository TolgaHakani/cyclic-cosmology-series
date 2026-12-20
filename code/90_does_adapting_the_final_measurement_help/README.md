# Paper 90 • Makale 90

Tolga Hakani, Cyclic Cosmology Series / Döngüsel Kozmoloji Serisi
Version 1.0 · 20 December 2026 · [DOI 10.5281/zenodo.25459121](https://doi.org/10.5281/zenodo.25459121)

**Son Ölçümü Değiştirmek İşe Yarar mı? — Ardışık Okumada Kuantum Belleğin Sınırı**  

**Does Adapting the Final Measurement Help? — The Limit of Quantum Memory in Sequential Readout**

## Model

Dört zaman kaydı, eşit önselli üç hız yasası, tek kullanımlık depolarizasyon kanalı ve üçüncü kayıt sonrasında yalnız klasik bilgi. S = max(1, 3p/2) ardışık okumanın optimum puanıdır. P = (1+TS)/3. T = 0 durumunda başarı 1/3'tür. Birlikte okuma sütunu erişilebilir bir alt sınırdır.

Four clock records, three equiprobable velocity laws, one depolarizing channel use and classical storage after the third record. The optimal sequential score is S = max(1, 3p/2), with success P = (1+TS)/3. At T = 0 success is 1/3. The joint-readout column is an achievable lower bound.

## Reproduction / Yeniden üretim

Run / Çalıştırın

    sha256sum -c SHA256SUMS.txt
    sh reproduce.sh

Tested / Denendi — Python 3.12.16, NumPy 2.3.5, SciPy 1.17.0, SymPy 1.14.0.
Use Python with assertions enabled. Values may vary in the last digits across linear algebra libraries.
Python doğrulamaları açık olmalıdır. Son basamaklar doğrusal cebir kitaplıkları arasında değişebilir.

* code/seq_gap_check.py — exact polynomial checks / tam cebir denetimi
* code/adaptive90check.py — 20,000 conditional measurements / 20.000 koşullu ölçüm
* code/phasecheck.py — 3,000 independent phase checks / 3.000 ayrı faz denetimi
* code/born90.py — direct physical Born probabilities and 500 sampled protocols / doğrudan Born olasılıkları ve 500 örnek protokol
* data/born90.csv — 13 channel coefficients per setting / her kaynak için 13 kanal katsayısı

Settings / Parametreler (s₀, q, v, a₀, d, g)

1. (4/5, 3/4, 9/10, 1/2, 2, 3)
2. (2/3, 1/3, 3/5, 2/5, 1, 2)
3. (4/5, 3/4, 9/10, 1/2, 2, 0)

P_classical_direct and P_Bell_direct are direct Born probabilities. P_sequential_opt is analytic. P_block_lower_bound uses an attainable protocol from Paper 89. The final column gives the expected additional correct decisions per million attempts relative to optimal sequential readout.

P_classical_direct ve P_Bell_direct doğrudan hesaplanan olasılıklardır. P_sequential_opt analitik sonuçtur. P_block_lower_bound Makale 89'daki erişilebilir protokole dayanır. Son sütun, en iyi ardışık okumaya göre milyon deneme başına beklenen ek doğru karar sayısını verir.

## Files / Dosyalar

H90_TR.tex and H90_EN.tex are the paper bodies; compile paper_TR.tex or paper_EN.tex with XeLaTeX (three passes). `reproduce.sh` rewrites the files in `data/`; run it on a copy to compare with the published values.

H90_TR.tex ve H90_EN.tex makale gövdeleridir; paper_TR.tex veya paper_EN.tex XeLaTeX ile üç kez derlenir. `reproduce.sh` `data/` içindeki dosyaları yeniden yazar; yayımlanan değerlerle karşılaştırmak için bir kopyada çalıştırın.

Text: CC BY 4.0. Code: MIT License. See LICENSE.
