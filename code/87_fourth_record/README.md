# Makale 87 · Paper 87

**Dördüncü Kayıt Ne Söyler? Kısmi bellekte bir durum silindiğinde ne kalır?**  
**What Does the Fourth Record Tell Us? What remains in partial memory when a state is erased?**

Tolga Hakani · Döngüsel Kozmoloji Serisi / Cyclic Cosmology Series · 2026  
DOI [10.5281/zenodo.25426731](https://doi.org/10.5281/zenodo.25426731)

Verilerin tümü yapaydır. All data are synthetic.

## Türkçe

Bu klasör makaledeki sayıları, tabloları ve üç şekli yeniden üretir. H87_TR.tex ve H87_EN.tex makale gövdeleridir; şekillerin iki dildeki vektör dosyaları figures altındadır.

- §1 aynı kadran okumalarını veren üç olası saat geçmişini (A, B, C) ve §3.2 ayarın ölçüm aralığına etkisini açıklar. Referans saati her zaman ayrıdır.
- §4, ortak s, q ve v altında dördüncü kübit hazırlamasının en iyi ikili ayrımını hesaplar (Önerme 2). §5–6 başlangıç zamanının ve dış aralık uzunluğunun neyi ayırt ettiğini gösterir.
- §7.3'teki iki kayıtlı sınamada ilk koşu ret eşiğini geçmedi (p = 0,126); ek tekrarlar ilk koşunun yerine geçmez. §8'deki fiziksel kontroller öneri aşamasındadır.
- Kaynak_Denetimi.md kaynakların ve atıfların denetim notudur; makale gövdesine dahil değildir. plans altındaki iki plan iç kayıttır, dış ön kayıt değildir.
- Kozmolojik gözlem, çarpıştırıcı olayı veya insan katılımcı verisi yoktur. Bir yaratıcıya olasılık atanmaz.

## English

This folder reproduces the numbers, tables and three figures of the paper. The article sources are H87_TR.tex and H87_EN.tex. Section 1 separates setting a dial from changing a running rate; Section 4 gives the optimal discrimination of a specified pair at common s, q and v; the first run of the two-record test in Section 7.3 did not reject (p = 0.126); the controls in Section 8 are proposals. There are no observations of cosmic cycles, collider events or human participants, and no probability is assigned to a creator.

## Yeniden üretim / Reproduction

Python 3.12 (tested with 3.12.16), NumPy 2.3.5, SciPy 1.17.0 and mpmath 1.3.0; Matplotlib 3.10.8 only for the figures. The numerical audit runs offline after installation and never modifies the stored tables.

    sha256sum -c SHA256SUMS.txt
    python3 -m pip install -r requirements.txt
    python3 -B check_text.py
    sh reproduce.sh

reproduce.sh checks both plan digests, runs the ten scripts in code/ (including code/review87.py) in a temporary directory and compares all 27 CSV files byte for byte. code/review87.py can also be run alone from the package root:

    python3 -B code/review87.py

It checks the three clock histories, the conditional and full averages of Section 8.2 and one exact comparison of all three model pairs. The figures can be redrawn in a copy of the package with `python3 -B code/figures.py` and `python3 -B code/clock_fig.py`; embedded fonts and PDF metadata depend on the environment. The script table is in code/README.md.

Code: MIT License. Text and tables: CC BY 4.0.
