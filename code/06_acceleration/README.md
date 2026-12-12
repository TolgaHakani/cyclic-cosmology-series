# Has Cosmic Acceleration Ended? — code and results

Supplementary material for T. Hakani, "Has Cosmic Acceleration Ended? The Past and Future of Acceleration for Ghost-Free Log-Periodic Dark Energy" (2026).

| File | Purpose |
|---|---|
| `gelecek.py` | Deceleration parameter q(t), acceleration onset and halts for a parameter set |
| `prof2.py` | Profile likelihood in eps (0.55–1.2); the other profile points are from Paper 2 |
| `mcmc.py` | Adaptive Metropolis–Hastings, uniform omega prior |
| `mcmc_log4.py` | Same, log-uniform omega prior, four starting points per data set |
| `sekiller6.py` | Figures 1–2 (TR and EN) |
| `allprof_*.npy` | Profile best fits (chi2, parameters) for Pantheon+ and DES-SN5YR |
| `chains*.npy` | MCMC chains: columns h, omega_b, omega_c, eps, omega, phi, chi2 |
| `postlog_des.npy` | Halt times for DES-SN5YR samples, log-uniform prior |

The scripts import the likelihood archived with Paper 2 (`veri_uyumu.py`, `sn_uyumu.py`, doi:10.5281/zenodo.24534969) and expect the Pantheon+ and DES-SN5YR data in `sn/` and `des/`; paths at the top of each script may need editing.

This record: doi:10.5281/zenodo.24624838

Related records: Paper 2 doi:10.5281/zenodo.24534874 · Paper 3 doi:10.5281/zenodo.24535059 · Paper 4 doi:10.5281/zenodo.24621881 · code doi:10.5281/zenodo.24534969

Requirements: Python 3, numpy, scipy, matplotlib. License: MIT.
