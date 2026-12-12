# Log-periodic primordial imprint: mode-equation solver and transfer factor

Code for T. Hakani (2026), "Log-Periodic Imprints Across the Conformal Crossover" (Paper 4).
Author: Tolga Hakani · ORCID 0009-0000-6677-1260 · License: MIT

| File | Purpose |
|---|---|
| `modlar.py` | Mode equation of a massless spectator field in the modulated quasi-de Sitter background; log-oscillation fit |
| `tarama.py` | Frequency, amplitude and tilt checks over (eps, omega), including non-linear cases |
| `transfer.py` | Transfer factor T(omega_log) at eps = 0.01 (saves `transfer.npy`) |
| `omega_profil.py` | Late-time chi^2 profile in omega at fixed eps (needs the Paper 2 likelihood code, doi:10.5281/zenodo.24534969, and the supernova data) |
| `sekiller.py` | Figures 1-2 of Paper 4 |

Related records: Paper 1 doi:10.5281/zenodo.24534634 · Paper 2 doi:10.5281/zenodo.24534874 · Paper 3 doi:10.5281/zenodo.24535059 · code doi:10.5281/zenodo.24534969

This record: Paper 4 doi:10.5281/zenodo.24621881

Requirements: Python 3, numpy, scipy, matplotlib.
