# Makale 78 · Paper 78

**Işınım döneminde serbest radyon** — Düz vakum ailesinde faz, sönüm ve iki zar arasındaki darbe oranı  
**The free radion during radiation domination** — Phase, damping and the interbrane pulse ratio in the flat vacuum family

Tolga Hakani · Döngüsel Kozmoloji Serisi / Cyclic Cosmology Series · 2026  
DOI [10.5281/zenodo.25386289](https://doi.org/10.5281/zenodo.25386289)

## Türkçe

Bu klasör makaledeki sayıları, tabloları ve şekli yeniden üretir. Hesap, Makale 76'nın düz vakum ailesinde ve Makale 77'nin ışınım arka planında en hafif homojen skaler kipin tek kip izdüşümüdür. Sayısal örneklerde w = 0,5779741114, g₊ = g₋ = 100 ve başlangıçta H/k = 0,01 alınır. İki hafif kipin birlikte ortaya çıktığı yumuşak sınır ve tam sınır problemi çözülmemiştir.

## English

This folder reproduces the numbers, tables and figure of the paper. The calculation is a single-mode projection of the lightest homogeneous scalar in the flat vacuum family of Paper 76 on the radiation background of Paper 77. The numerical examples use w = 0.5779741114, g₊ = g₋ = 100 and an initial H/k = 0.01. The soft-boundary limit with two light modes and the full boundary problem are not solved.

## Betikler / Scripts

Python 3.12; tested versions are in requirements.txt and out/versions.txt. Run in a writable copy with assertions enabled (no -O).

    python -m pip install -r requirements.txt
    python h78.py > out/checks.txt
    python crosscheck.py > out/crosscheck.txt
    python window.py
    python residual.py > out/residual.txt
    python plot.py

- h78.py — spectrum, norm, ζ, S, pulse transfer T, WKB comparison, forced and early-time tests. Writes out/geometry.csv, out/wkb.csv, out/forced.csv, out/early.csv, out/trace_r*.csv; compares D, C and m_T,1/k with ref77.csv (the olcek77.csv table of Paper 77).
- crosscheck.py — algebraic identities of the restricted action and a direct flight-time test of the pulse transfer.
- window.py — first crossing of the free envelope and the radiation term for zero initial data (out/window.csv).
- residual.py — linearised five-dimensional field equations: the five coefficients at zero shear, the five mixed coefficients and the bulk projection (out/residual.txt).
- plot.py — Figure 1 in English (out/wkb.pdf) and Turkish (out/wkb_TR.pdf) from out/trace_r*.csv.

In out/geometry.csv, lambda0 is m₀²/k², mT is m_T,1/k, S the dimensionless force, Treal/Timag the pulse transfer, Amax01 and Qeq01 the amplitude bound and the equilibrium amplitude at H/k = 0.01; rows with inf are the rigid-boundary check. Last digits may depend on library versions. SHA256SUMS.txt lists the files of this folder.

Code: MIT licence (LICENSE). Paper: CC BY 4.0.
