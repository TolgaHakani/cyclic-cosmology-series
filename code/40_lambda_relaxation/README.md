# Paper 40 / Makale 40 — Small and Positive, but Not from the Mirror

**Küçük ve Pozitif, ama Aynadan Değil: İki Braneli Aeon Kozmolojisinde Kozmolojik Sabitin Gevşemesi**

Tolga Hakani — Preprint, version 1, 2 December 2026
DOI: [10.5281/zenodo.24731332](https://doi.org/10.5281/zenodo.24731332)

## Contents / İçerik

| File | Purpose |
|---|---|
| `iki_brane.py` | Exact static two-brane de Sitter solution in AdS5: H on our brane vs. mirror vacuum, separation, energy parity (L = 0), Einstein-equation check |
| `erime.py` | Steinhardt–Turok relaxation: barrier melting threshold T* = M(2π/β)^(1/n), roll of the relaxing field, thresholds on T_h/T_γ, trace-anomaly heating estimate, collision-kick bound |
| `sekil40.py` | Figure 1 (EN and TR) |
| `*_cikti.txt`, `erime.json` | Outputs |
| `fig1_en.pdf`, `fig1_tr.pdf` | Figure |

## Run / Çalıştırma

```
python3 iki_brane.py
python3 erime.py
python3 sekil40.py
```
Requires Python 3 with numpy, scipy, matplotlib.

## Citation

T. Hakani, "Small and Positive, but Not from the Mirror: Cosmological-Constant Relaxation in a Two-Brane Aeon Cosmology", Zenodo preprint (2026), doi:10.5281/zenodo.24731332.

Code: MIT licence (see `LICENSE`). Text: CC BY 4.0.
