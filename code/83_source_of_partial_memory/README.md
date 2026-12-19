# Makale 83 · Paper 83

**Kısmi Belleğin Kaynağı** — Durum, süreç, aktarım ve okunabilir kayıt  
**The Source of Partial Memory** — State, process, transfer and readable records

Tolga Hakani · Döngüsel Kozmoloji Serisi / Cyclic Cosmology Series · 2026  
DOI [10.5281/zenodo.25417909](https://doi.org/10.5281/zenodo.25417909)

## Türkçe

Bu klasör makaledeki sayıları, tabloları ve iki şekli yeniden üretir. Hesap dört parçadan oluşur. Birincisi tek kübitte bilinmeyen tek adım katsayısını, önceki seçimin yeniden kullanılma olasılığından sabit ve asimetrik okuma hataları altında ayıran üç deneyi kurar. İkincisi yarım tur simetrili faz dizisinde, Makale 64'ün ağırlıklarıyla doğrusal yanıtın varyansını ve dördüncü momentini hesaplar; varyans eksen korunma olasılığından bağımsızdır, dördüncü moment değildir. Üçüncüsü iki ve dört kayıt için yeterli eşikleri, kazançların sadeleşmesini ve altıncı harmonik öngörüsünü verir. Dördüncüsü girdi yuvarlamasının payını, Gauss dışı bir açı gürültüsünü ve ortak hata örneğini denetler. Faz yasası ek bir varsayımdır. Hesap, tek büyük olayla aynı toplam seyrelmeyi veren soğurma olaylarını ele alır; bu olaylar ayrı kozmolojik döngüler sayılmaz. Bunlar model hesapları ve yapay verilerdir, gökyüzü ölçümü değildir.

## English

This folder reproduces the numbers, tables and two figures of the paper. The calculation has four parts. The first sets up three single-qubit experiments that separate an unknown one-step coefficient from the probability of reusing a previous choice, under fixed asymmetric readout errors. The second computes the variance and the fourth moment of the linear response in a phase sequence with half-turn symmetry, using the weights of Paper 64; the variance does not depend on the axis retention probability, the fourth moment does. The third gives sufficient thresholds for two and four records, the cancellation of gains and the prediction for the sixth harmonic. The fourth checks the margin from input rounding, a non-Gaussian angle noise and a shared-error example. The phase law is an additional assumption. The calculation treats absorption events that give the same total dilution as a single large event; these events are not counted as separate cosmological cycles. These are model calculations and synthetic data, not sky measurements.

## Betikler / Scripts

Python 3 with NumPy and Matplotlib, and a POSIX shell. requirements.txt pins NumPy 2.3.5 and Matplotlib 3.10.8; the tables were also reproduced with Python 3.13, NumPy 2.5.3 and Matplotlib 3.11.2, and with the Haswell and Nehalem kernels of OpenBLAS. Run in a writable copy.

    sha256sum -c SHA256SUMS.txt
    sh reproduce.sh
    sha256sum -c SHA256SUMS.txt

The run rewrites eleven CSV files and writes four figure files (axisTR.pdf, axisEN.pdf, readTR.pdf, readEN.pdf), which are not part of this archive.

- tools83.py — shared routines: the weights of Paper 64, Eq. (3.3), and the analytic variance and standardised fourth moment K (not the excess kurtosis).
- qubit.py — qubit.csv: 15 constructed experiments with expected counts rounded to integers, the estimates of p and h and the outer interval for h (Table 1).
- response.py — moments.csv: amplitude, K at r = 0, 0.5, 0.8, 1 and the root of K = 3 for the seven sequences (Table 2; an empty r_at_3 means no root in [0, 1]); fourier.csv: 42 cases in which two separate computations of the moments are compared.
- records.py — readable.csv: sufficient thresholds for two bounded records (60 rows); harmonics.csv: Q2, Q4, Q6 and the inversion under Gaussian angle noise (36 rows); separation.csv: boundary values of r for three error widths.
- identities.py — inversion.csv: recovery of the correlations from equal-weight sums; it also checks the equality of the two endpoint distributions with exact fractions and the bound on the higher-level factor.
- check.py — simulation.csv: direct simulation of 240000 independent histories for each of 12 parameter pairs (seed 8301); records.csv: four complex records with unknown gains, 160000 pairs for each of three lags.
- audit.py — rounding.csv: the amplitude when each input varies by half a unit in its last digit, with the weighted and equal-weight roots; controls.csv: the wrapped Cauchy example and the shared-error example.
- figures.py — the two figures in both languages.

## Veri / Data

input64.csv is the only external input: the seven rows of variant A in Table 1 of Paper 64 (DOI 10.5281/zenodo.25279360) with n, c, b/(1−c), d and p. The p of Eq. (3.3) there is written p_v in this paper. All other data are analytic or synthetic.

## Yuvarlama / Rounding

Makale 64'ün katsayıları üç dört basamağa yuvarlanmış olarak verilmiştir. Bu pay genliği üçüncü anlamlı basamakta (n = 49 için 6,0668–6,0813; Makale 64, Tablo 4 değeri 6,08), kökleri ve sınır değerlerini beşinci ondalıkta oynatır. Bu nedenle makale genliği üç anlamlı basamakla, kökleri ve ε_K = 0,02 sınır değerlerini dört ondalıkla verir. CSV dosyaları yuvarlanmış girdilerden hesaplanan değerleri on basamakla tutar. Bu aralık yalnız girdi yuvarlamasını yansıtır, istatistiksel güven aralığı değildir.

The coefficients of Paper 64 are given rounded to three or four digits. This margin moves the amplitude in its third significant digit (6.0668–6.0813 at n = 49; Table 4 of Paper 64 has 6.08) and the roots and boundary values in the fifth decimal. The paper therefore gives the amplitude to three significant digits, and the roots and the boundary values for ε_K = 0.02 to four decimals. The CSV files keep the values computed from the rounded inputs to ten digits. This range reflects input rounding alone and is not a statistical confidence interval.

Code: MIT License. Text and tables: CC BY 4.0.
