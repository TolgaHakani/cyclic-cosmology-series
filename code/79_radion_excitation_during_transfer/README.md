# Makale 79 · Paper 79

**Enerji aktarımı sırasında radyonun uyarılması** — Bozunma hızı, kalan salınım ve iki zar arasındaki darbe oranı  
**Radion excitation during energy transfer** — Decay rate, residual oscillations and the interbrane pulse ratio

Tolga Hakani · Döngüsel Kozmoloji Serisi / Cyclic Cosmology Series · 2026  
DOI [10.5281/zenodo.25409094](https://doi.org/10.5281/zenodo.25409094)

## Türkçe

Bu klasör makaledeki sayıları ve tabloları yeniden üretir. Hesap, Makale 76'nın düz vakum ailesinde basınçsız maddenin ışınıma bozunması sırasında en hafif homojen skaler kipin tek kip izdüşümüdür; yalnız iz kuvveti ve Z = 1 kullanılır. Sayısal örneklerde w = 0,5779741114, g₊ = g₋ = 100 ve başlangıçta H/k = 0,01 alınır. Ağır kip sınırı kulenin toplam darbe sinyalini sınırlamaz. Mikroskobik bozunma, iki hafif kipli yumuşak sınır ve tam beş boyutlu sınır problemi çözülmemiştir.

## English

This folder reproduces the numbers and tables of the paper. The calculation is a single-mode projection of the lightest homogeneous scalar in the flat vacuum family of Paper 76 while dust decays into radiation, with the trace force alone and Z = 1. The numerical examples use w = 0.5779741114, g₊ = g₋ = 100 and an initial H/k = 0.01. The heavy-mode bound does not control the pulse signal of the full tower. Microscopic decay, the soft limit with two light modes and the full five-dimensional boundary problem are not solved.

## Betikler / Scripts

Python 3.12 and a C++17 compiler; tested versions are in requirements.txt. Run in a writable copy with assertions enabled (no -O).

    python -m pip install -r requirements.txt
    python geometry.py
    python response.py > out/run.txt
    python slow.py > out/slow.txt
    python residual.py > out/residual.txt
    python check.py > out/check.txt
    python smooth.py
    python tower.py
    python compare.py
    cd threshold
    python run.py > repeat.csv

- geometry.py — spectrum, norm and the integrals I, B, Φ_D, J, K; initial scales U, A_max,i, Q*,i and the threshold δ (out/geometry.csv; Table 2).
- response.py — remnant amplitude for four preparations (dust, zero, rest, track) by a direct solver and by the Green function; formal crossing scale (out/response.csv, out/run.txt; Table 4).
- expansion.py, slow.py — slow endpoint expansion, the sufficient rate γ_safe and the central estimate γ_c (out/slow.csv; Table 2).
- threshold/ — full decay integration with an order-30 Taylor method in C++ (Table 3). H79_Yavas_Esik.zip is the original package of this test as exchanged during review; threshold/ is its unpacked copy.
- check.py — cutoff and tolerance test, fast zero-data root (out/check.csv).
- smooth.py — two-stage onset at fixed late rate (out/smooth.csv; Table 1).
- tower.py — first excited scalar, its bound at Γ/m₀ = 0.1, orthogonality, boundary and projection checks (out/tower.csv; Table 5).
- residual.py — linearised five-dimensional equations: shear and trace profiles, tz cancellation, bulk projection, Riesz identity and both endpoint conditions (out/residual.txt).
- compare.py — compares the physical columns of out/ with ref/ (relative 2e-8, absolute 1e-14); error and convergence columns are excluded.

In out/response.csv the cos and sin coefficients multiply the asymptotic radiation basis; A is their norm times U. In out/smooth.csv the column s is m₀σ and relative is the suppression ratio. Last digits of logs and error columns depend on library versions; use compare.py rather than byte comparison. SHA256SUMS.txt lists the files of this folder.

Code: MIT licence (LICENSE). Paper: CC BY 4.0.
