# Henüz Görülmemiş Galaksiler / Galaxies Not Yet Seen — kod / code

Tolga Hakani (2026). İlk-ışık kırmızıya kayması, gelecekteki görünürlük kabuğu ve olay ufku.
First-light redshifts, the future visibility shell and the event horizon in ghost-free log-periodic dark energy.
DOI: [10.5281/zenodo.24636622](https://doi.org/10.5281/zenodo.24636622)

## Dosyalar / Files
- `ufuk.py` — arka plan, konformal zaman, ufuklar, ilk-ışık kırmızıya kayması / background, conformal time, horizons, first-light redshift.
- `analiz.py` — ε taraması ve asimptotik yasanın sınanması / eps scan and test of the asymptotic law → `scan.npy`, `asym_*.npy`, `asym.json`.
- `posterior.py` — Hızlanma makalesinin MCMC zincirlerinden sonsal / posterior from the MCMC chains of the acceleration paper (10.5281/zenodo.24624838):
  `python3 posterior.py chains.npy` → `post_{pp,des}.npy`, `posterior.json`.
- `sekil11.py` — Şekiller / figures `fig{1,2,3}_{en,tr}.pdf`.
- `veri_uyumu.py` — Makale 2 arka plan modülü (yalnızca `f_de` ve `OMG_R` kullanılır) / Paper 2 background module.
- `posterior.json`, `scan.npy`, `asym.json`, `post_*.npy` — makaledeki sonuçlar / results used in the paper.

Sıra / order: `python3 analiz.py` → `python3 posterior.py chains.npy` → `python3 sekil11.py`.
Gereksinimler / requirements: Python 3, numpy, scipy, matplotlib.

## İlgili çalışmalar / Related
Makale 2: 10.5281/zenodo.24534874 · Makale 3: 10.5281/zenodo.24535059 · Hızlanma: 10.5281/zenodo.24624838 · Sönüm: 10.5281/zenodo.24626400

Lisans / License: MIT
