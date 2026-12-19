# Makale 80 · Paper 80

**Kip kulesinin toplam darbe sinyali** — Yavaş madde yanıtı ve ağır skalerlerin katkısı  
**The pulse signal of the mode tower** — Slow matter response and the contribution of heavy scalars

Tolga Hakani · Döngüsel Kozmoloji Serisi / Cyclic Cosmology Series · 2026  
DOI [10.5281/zenodo.25410877](https://doi.org/10.5281/zenodo.25410877)

## Türkçe

Bu klasör makaledeki sayıları ve tabloları yeniden üretir. Hesap, Makale 76'nın düz vakum ailesinde dört geometri (r = 1, 2, 5, 10) için ilk 32 skaler kipi, yavaş toplamın kapalı çözümünü ve 768 kip evrimini kapsar. Sayısal örneklerde w = 0,5779741114, g₊ = g₋ = 100 ve başlangıçta H/k = 0,01 alınır. Sonuçlar doğrusal modelde hazırlanmış başlangıç verileri, pozitif zar zamanı, sabit uçlar ve Z = 1 için geçerlidir. Serbest ağır kip nüfusu ve doğrusal olmayan sınır etkileri kapsam dışıdır. Anlık sinyalin sıfır geçişinde bağıl hata için bir iddia yoktur.

## English

This folder reproduces the numbers and tables of the paper. The calculation covers the first 32 scalar modes, the closed solution of the slow sum and 768 mode evolutions for four geometries (r = 1, 2, 5, 10) in the flat vacuum family of Paper 76. The numerical examples use w = 0.5779741114, g₊ = g₋ = 100 and an initial H/k = 0.01. The results hold for prepared initial data in the linear model, positive-brane time, fixed endpoints and Z = 1. A free heavy population and nonlinear boundary effects are not covered. No claim is made about a relative error at a zero of the instantaneous signal.

## Betikler / Scripts

Python 3, the packages in requirements.txt, g++ and a POSIX shell. Run in a writable copy with assertions enabled (no -O).

    sha256sum -c SHA256SUMS.txt
    python -m pip install -r requirements.txt
    sh reproduce.sh

The run writes out/ and checks the physical columns of ten tables against ref/ with relative tolerance 1e-6 and absolute tolerance 1e-17. Error columns are diagnostic and excluded from the comparison. All time variables in solve.cpp are in units of the individual inverse mass; the width and rate columns of the CSV files refer to the light mass.

- spectrum.py — integrated Legendre basis with endpoint masses. spectrum.csv: 32 modes per geometry with f(0) = 1, q = K/λ and the signed slow scalar coefficient. geo.csv: endpoint values of S and the light share (Table 1). static.csv: convergence on 201 nodes.
- validate.py — leading high-frequency expressions at indices 31, 127 and 255 (asymptotic.csv); rescaled-field DOP853 against the physical-field Taylor evolution for the first three modes at unit rate (validate.csv).
- direct.py, solve.cpp, start.py — order-30 Taylor evolution of each mode with dust data and late radiation matching. direct.csv records A/|U|, with a second step and cutoff for modes 0–2.
- expansion.py, totals.py — endpoint bound of Paper 79 and the sums. bands.csv: individual amplitudes and bounds. totals.csv: finite sums, heavy part, ratios and the analytic bound on the omitted tail (Tables 2 and 3).
- check_cheb.py — strong-form Chebyshev–Lobatto collocation at degrees 88 and 112 (chebyshev.csv). It does not test the time evolution.
- phase_tail.py — endpoint angles and mean-potential term of the phase relation (phase.csv); two flat-response scale estimates of the tail beyond mode 31 (tailcheck.csv). These estimates are separate from the bound used in the paper.
- compare.py — comparison of out/ with ref/.

Code: MIT License. Text and tables: CC BY 4.0.
