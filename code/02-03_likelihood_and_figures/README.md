# Ghost-free log-periodic dark energy — numerical checks, figures and preliminary fits

Code accompanying T. Hakani (2026), three companion preprints on a cyclic-cosmology programme:
- Paper 1 (philosophy): https://doi.org/10.5281/zenodo.24534634
- Paper 2 (dark energy, data analysis): https://doi.org/10.5281/zenodo.24534874
- Paper 3 (conformal folding): https://doi.org/10.5281/zenodo.24535059
- This code: https://doi.org/10.5281/zenodo.24534969
Author: Tolga Hakani · ORCID 0009-0000-6677-1260 · License: MIT

## Model
w(a) = -1 + eps * sin^2(omega * ln a + phi)   (always w >= -1)

## Files
| File | Purpose |
|---|---|
| `kozmoloji_gorseller.py` | Figures 1–6 of Paper 2 and all numerical checks (closed-form density, CPL mapping, consistency relation). Run: `python3 kozmoloji_gorseller.py` |
| `katlanma_gorseller.py` | Figures 7–9 of Paper 3 (Theorem 1, folding rule, frequency transfer) |
| `veri_uyumu.py` | Background model and DESI DR2 BAO + BBN + CMB theta_* likelihood |
| `uyum_calistir.py` / `uyum_sekil.py` | BAO-only fits and Figure 10 |
| `sn_uyumu.py` | Pantheon+ and DES-SN5YR (Dovekie) supernova likelihoods, absolute magnitude marginalized analytically |
| `sn_calistir.py` | Fits with supernovae: `python3 sn_calistir.py <zmin> [pp|des]` |
| `sn_profil.py` | Fixed-eps profile likelihood: `python3 sn_profil.py [pp|des]` |
| `uyum_sekil_sn.py` | Figure 11 |

## Data (not redistributed; download from the original sources)
- Pantheon+: https://github.com/PantheonPlusSH0ES/DataRelease → `Pantheon+_Data/4_DISTANCES_AND_COVAR/Pantheon+SH0ES.dat`, `Pantheon+SH0ES_STAT+SYS.cov` → place in `sn/`
- DES-SN5YR (Dovekie): https://github.com/des-science/DES-SN5YR → `4_DISTANCES_COVMAT/DES-Dovekie_HD.csv` (save as `des/HD.csv`) and `STAT+SYS.npz` (save as `des/STATSYS.npz`). Note: the `.npz` stores the packed upper triangle of the **inverse** covariance, in the same order as `DES-Dovekie_HD.csv` (not the metadata file).
- DESI DR2 BAO values are hard-coded from arXiv:2503.14738, Table 4.

## Requirements
Python 3, numpy, scipy, matplotlib, pandas.

## Caveats
Background-level analysis only; CMB represented by the compressed theta_* constraint; best fits and profile likelihoods, no MCMC.
