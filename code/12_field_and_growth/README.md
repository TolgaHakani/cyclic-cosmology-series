# Salınımın Ardındaki Alan / A Field Behind the Oscillation — kod / code

Tolga Hakani (2026). Kanonik skaler gerçekleme ve yapı büyümesi / canonical scalar realization and structure growth
for ghost-free log-periodic dark energy.
DOI: [10.5281/zenodo.24636914](https://doi.org/10.5281/zenodo.24636914)

## Dosyalar / Files
- `alan.py` — kanonik skaler yeniden inşası φ(x), V(x); sivri uç eğimlerinin denetimi / field reconstruction and cusp-slope check.
- `buyume.py` — büyüme denklemi, σ8 (EH98 + Planck A_s), fσ8, S8; SDSS RSD (Alam+2021) ve KiDS-Legacy S8 (Wright+2025) χ².
- `lcdm_fit.py` — aynı veriye ΛCDM uyumu / LCDM fit to the same data: `python3 lcdm_fit.py <Makale 2 olabilirlik klasörü / Paper 2 likelihood folder>`.
- `posterior_g.py` — Hızlanma makalesi zincirlerinden sonsal / posterior from the chains of 10.5281/zenodo.24624838: `python3 posterior_g.py chains.npy`.
- `sekil12.py` — Şekiller / figures `fig{1,2}_{en,tr}.pdf` (needs `chains.npy`).
- `veri_uyumu.py` — Makale 2 arka plan modülü / Paper 2 background module.
- `lcdm_fit.npy`, `posterior_g.json`, `postg_*.npy` — makaledeki sonuçlar / results used in the paper.

Gereksinimler / requirements: Python 3, numpy, scipy, matplotlib.

## İlgili çalışmalar / Related
Makale 2: 10.5281/zenodo.24534874 · Hızlanma: 10.5281/zenodo.24624838 · Makale 10: 10.5281/zenodo.24636084 · Makale 11: 10.5281/zenodo.24636622

Lisans / License: MIT
