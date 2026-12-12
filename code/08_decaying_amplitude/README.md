# Decaying oscillation amplitude — code and results

Supplementary material for T. Hakani, "A Decaying Oscillation Amplitude for Ghost-Free Log-Periodic Dark Energy" (2026).

| File | Purpose |
|---|---|
| `sonum.py` | Closed-form density F(x) for eps(x)=eps0 exp(-gamma x), checked against quadrature |
| `modlar_d.py` | Paper 4 mode equation with decaying amplitude; fits tilt, running, log-periodic frequency |
| `sonuclar_modlar.json` | Mode-equation results (Table 1) |
| `mcmc_d.py` | Adaptive Metropolis–Hastings for (h, omega_b, omega_c, eps0, omega, phi, gamma) |
| `chains_d.npy` | Chains: columns h, omega_b, omega_c, eps0, omega, phi, gamma, chi2 |
| `sekil8.py` | Figure 1 (TR and EN) |

This record: doi:10.5281/zenodo.24626400

Requires the Paper 2 likelihood (doi:10.5281/zenodo.24534969) and the Pantheon+/DES-SN5YR data; paths may need editing. Python 3, numpy, scipy, matplotlib. License: MIT.
