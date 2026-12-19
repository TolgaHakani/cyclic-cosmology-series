# Makale 81 · Paper 81

**Hangi gözlemciler tekrarlanan görüntüler görür?** — Kompakt düz uzaylarda en küçük hacim ve üç-küreyle karşılaştırma  
**Which Observers See Repeated Images?** — Minimum volumes of compact flat spaces and comparison with the three-sphere

Tolga Hakani · Döngüsel Kozmoloji Serisi / Cyclic Cosmology Series · 2026  
DOI [10.5281/zenodo.25413727](https://doi.org/10.5281/zenodo.25413727)

## Türkçe

Bu klasör makaledeki sayıları ve tabloları yeniden üretir. Hesap, yönlendirilebilir altı kompakt düz uzay tipinde (E1–E6) en yakın topolojik görüntüsü en az D uzakta olan gözlemcilerin payını ve bu payın 0,05, 0,50 ve 0,95 olduğu aday metriklerin hacmini kapsar. E1 sonucu kesindir. E2–E6 satırları sayısal adaydır; altlarındaki hacimler yönlü yuvarlama kullanmayan bir kutu taramasıyla sınanmıştır, bu bir kanıt değildir. Yönlendirilemeyen tipler (E7–E10) kapsam dışıdır. İkinci bölüm üç-küre hacminin eğrilik verisine duyarlılığını verir.

## English

This folder reproduces the numbers and tables of the paper. The calculation covers, for the six orientable compact flat space types (E1–E6), the fraction of observers whose nearest topological image is at least D away, and the volume of candidate metrics at which this fraction is 0.05, 0.50 and 0.95. The E1 result is exact. The E2–E6 rows are numerical candidates; volumes below them were tested with a box scan that does not use directed rounding, which is not a proof. The non-orientable types (E7–E10) are not covered. The second part gives the sensitivity of the three-sphere volume to the curvature data.

## Betikler / Scripts

Python 3 with NumPy and SciPy, g++ (C++17) and a POSIX shell. Tested on Linux with Python 3.12, NumPy 2.3.5 and SciPy 1.17.0. Run in a writable copy.

    sha256sum -c SHA256SUMS.txt
    sh reproduce.sh
    sha256sum -c SHA256SUMS.txt

The run rewrites five CSV files and sublevels.txt. With other library versions the last digits, the Sobol samples and the box counts may change. Lengths are in units of D.

- geometry.py, tables.py — observer fractions and candidate metrics. points.csv: 18 rows. For E2, E4 and E5 the planar basis is (a,0),(a/2,b); for E3 it is (a,0),(0,b); c is the pitch of one screw generator. For E6 the translation periods are (2a,2b,2c). In the E1 row a, b, c are only volume factors. V_ref_units is V/V_ref. Solved lengths are increased by 1e-10 (1e-9 in the first E6 row) and both planar basis vectors of E2, E4 and E5 are multiplied by 1+1e-10, so that rounding does not push a candidate below its target fraction. Use the full values of points.csv as sampling input, not the rounded table.
- family.csv — threshold of the second E6 family (a = b = 1/2) at fraction 0.05.
- bounds.cpp — scan of volumes below each candidate. sublevels.txt holds type, fraction and volume W per row. In bounds.csv, excluded = 1 means that every box was rejected; the program exits with a failure code if any box stays undecided.
- check.py — a separate implementation in the original coordinates with distance tolerance 1e-12. validation.csv gives the Sobol fraction minus the integral fraction. E1 is checked directly on the lattice.
- curvature.csv — three-sphere volumes. The CMB_sym row uses σ = 0.00585 for the sensitivity estimate only; the published asymmetric summary is kept in the text. The model and closed rows are the comparisons with Paper 72.

Code: MIT License. Text and tables: CC BY 4.0.
