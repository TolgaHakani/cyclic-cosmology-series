# Euclid and DESI forecasts — code and results

Supplementary material for T. Hakani, "What Euclid and DESI Can and Cannot Tell Us About Ghost-Free Log-Periodic Dark Energy" (2026).

| File | Purpose |
|---|---|
| `guc.py` | Linear P(k) (Eisenstein–Hu no-wiggle, sigma8=0.811) and growth |
| `bao_tahmin.py` | Euclid BAO errors from survey specs, calibrated on DESI DR1 (0.52% at 18 Gpc^3) |
| `ayirt.py`, `ayirt2.py` | Asimov mock data and regime-discrimination fits (Table 2) |
| `oznitelik.py`, `tespit.py` | Fisher forecast for the log-periodic primordial imprint and detection significance |
| `sekil9.py` | Figure 1 (TR and EN) |
| `*.npy` | Saved results |

This record: doi:10.5281/zenodo.24626965 · Companion paper: doi:10.5281/zenodo.24626400

Requires the Paper 2 likelihood (doi:10.5281/zenodo.24534969) and Pantheon+ data; paths may need editing. Python 3, numpy, scipy, matplotlib. License: MIT.
