# İz mi, Aktarım mı? / Imprint or Transfer? — kod / code

Tolga Hakani (2026). Weyl-değişmez pertürbasyon taşıyıcıları, CPT-simetrik evren ve log-periyodik karanlık enerji.
DOI: [10.5281/zenodo.24636084](https://doi.org/10.5281/zenodo.24636084)

## Dosyalar / Files
- `xi_iz_ft.py` — minimal olmayan bağlaşım ξ ile mod denklemi; Bunch–Davies başlangıç, ortak son zamanda değerlendirme.
  Mode equation with non-minimal coupling ξ, evaluated at a common final time.
  `python3 xi_iz_ft.py 0.1 3.0` ve / and `python3 xi_iz_ft.py 0.023 1.5`
  Çıktı / output: `xi_iz_ft_{eps}_{om}.npy`, sütunlar / columns: xi, tilt, A, w_log, rms.
- `modlar.py` — Makale 4 arka planı (lnH, epsH) / Paper 4 background.
- `sekil10.py` — Şekil / Figure `fig_xi_{en,tr}.pdf`.
- `xi_iz_ft_0.1_3.0.npy`, `xi_iz_ft_0.023_1.5.npy` — makaledeki sonuçlar / results used in the paper.

Gereksinimler / requirements: Python 3, numpy, scipy, matplotlib.

## İlgili çalışmalar / Related
Makale 1–4: 10.5281/zenodo.24534634, 24534874, 24535059, 24621881; Sönüm 24626400; Tahmin 24626965.

Lisans / License: MIT
