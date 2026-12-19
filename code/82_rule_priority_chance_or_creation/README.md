# Makale 82 · Paper 82

**Kural Her Döngüde Aynıysa Rastlantı mı, Yaratılmışlık mı?** — Sonsuz geçmişte zorunluluk, açıklama ve bellek  
**If the Rule Is the Same in Every Cycle: Chance or Creation?** — Necessity, explanation and memory in an infinite past

Tolga Hakani · Döngüsel Kozmoloji Serisi / Cyclic Cosmology Series · 2026  
DOI [10.5281/zenodo.25417053](https://doi.org/10.5281/zenodo.25417053)

## Türkçe

Bu klasör makaledeki sayıları, tabloları ve iki şekli yeniden üretir. Hesap dört parçadan oluşur. Birincisi tek kübitte üç kanal modelini (üniter, kısmi bellek, çekme) ve çok düzeyli Schur ailesini sınar; sonsuz geçmişe izin veren durum kümesinin boyutunu ve tam durum dizilerinin görmediği kural parametrelerinin sayısını verir. İkincisi Makale 80'in kip verisinde iki sürenin ters problemini çözer: genleşmesiz model ilk iki kipe uydurulur, sonraki iki kip dışarıda tutulur. Üçüncüsü uyumun genleşme düzeltmesinin ne kadarını katsayılara aldığını ve boş bir aramanın iki model arasında sağladığı logaritmik desteği hesaplar. Dördüncüsü r = 1, β = 0,1, s = 9 örneğini ayrı bir zaman integrasyonuyla denetler. Bunlar model hesaplarıdır, gökyüzü ölçümü değildir.

## English

This folder reproduces the numbers, tables and two figures of the paper. The calculation has four parts. The first tests three single-qubit channel models (unitary, partial memory, pull) and a multi-level Schur family; it gives the dimension of the set of states that admit an infinite past and the number of rule parameters that complete state histories do not see. The second solves the two-time inverse problem on the mode data of Paper 80: the expansion-free model is fitted to the first two modes and the next two are held out. The third computes how much of the expansion correction the fit absorbs into its coefficients, and the logarithmic support that a null search gives between two models. The fourth checks the example r = 1, β = 0.1, s = 9 with a separate time integration. These are model calculations, not sky measurements.

## Betikler / Scripts

Python 3 with NumPy, SciPy and Matplotlib, and a POSIX shell. requirements.txt pins NumPy 2.3.5, SciPy 1.17.0 and Matplotlib 3.10.8; the tables were also reproduced with NumPy 2.5.3 and SciPy 1.18.1. Run in a writable copy.

    sha256sum -c SHA256SUMS.txt
    sh reproduce.sh
    sha256sum -c SHA256SUMS.txt

The run rewrites nine CSV files and writes four figure files (memoryTR.pdf, memoryEN.pdf, inverseTR.pdf, inverseEN.pdf), which are not part of this archive.

- channels.py — channels.csv: Kraus form against the Bloch-vector map for the three qubit models (60 rows); probe.csv: depth and one-step distinguishing probability (Table 1); noise.csv: lag-one estimate of p from one simulated classical trajectory of 100000 steps (seed 8201); dimension.csv: Schur family for d = 2, 3, 4, 8.
- modes.py — inverse.csv: 24 cases (four geometries, six transfer choices) with the fitted A, B, the discriminant, the held-out error and the fitted rate and width (Table 2, Figure 2); perturb.csv: the same fit after changing R1 by ±0.1 and ±1 percent.
- audit.py — residuals.csv: correction per unit X, raw and residual difference and the absorbed share for all 96 rows; information.csv: likelihood ratio and bits for three pairs of alarm probabilities.
- expansion.py — expansion.csv: separate integration with DOP853 at two cutoffs (Appendix B, Table 4).
- figures.py — the two figures in both languages, from inverse.csv.

## Veri / Data

input80.csv holds 96 rows selected from bands.csv of Paper 80 (DOI 10.5281/zenodo.25410877): four geometries r = 1, 2, 5, 10, six transfer choices and the first four modes. Columns: r, mode n, beta = Γ/m0, width = m0σ, freq = m_n/m_0, amp = R_n, pulse = P_n, weight = |U_n T_n|. The scripts fit the response pulse/weight.

## Son basamaklar / Last digits

channels.csv, dimension.csv ve expansion.csv dosyalarının son basamakları OpenBLAS'ın seçtiği işlemci çekirdeğine bağlıdır. SHA256SUMS.txt içindeki değerler AVX-512 (SkylakeX) çekirdeğiyle üretilmiştir. Başka bir çekirdekte (örneğin Haswell veya Nehalem) yeniden üretimden sonra bu üç dosyanın satırı FAILED verir; öteki altı tablo bayt bayt aynıdır. İş parçacığı sayısı sonucu değiştirmez. Makaledeki sonuçlar etkilenmez.

The last digits of channels.csv, dimension.csv and expansion.csv depend on the CPU kernel chosen by OpenBLAS. The values in SHA256SUMS.txt were produced with the AVX-512 (SkylakeX) kernel. With another kernel (for example Haswell or Nehalem, selectable with OPENBLAS_CORETYPE) these three lines report FAILED after the run; the other six tables are identical byte for byte. The number of threads has no effect. The results of the paper are not affected.

| Kernel | δ_R, cutoff 36 | E_2, cutoff 36 | fitted β |
|---|---|---|---|
| SkylakeX | 3.44e-10 | −1.51068e-6 | 0.072911838 |
| Haswell | 4.06e-10 | −1.51079e-6 | 0.072911838 |
| Nehalem | 2.77e-10 | −1.51052e-6 | 0.072911838 |

In channels.csv and dimension.csv the differences are at most 1.2e-16. For this reason Table 4 of the paper gives δ_R as a bound and E_2 to three significant digits.

Code: MIT License. Text and tables: CC BY 4.0.
