# Paper 43 — Hawking points and shared black holes

Code for: T. Hakani, *Hawking Points and Shared Black Holes: Why the Aeon Crossover Cannot Run on Hawking Radiation*, Zenodo preprint (2026), doi:10.5281/zenodo.24861773

| File | What it does |
|---|---|
| `hawking_nokta.py` | Causal (light-cone and acoustic) radius of a Hawking point in the reciprocal gluing of Paper 22 (Planck 2018); comoving density of the previous aeon's final black holes from the Sheth–Tormen mass function (Eisenstein–Hu transfer, asymptotic growth factor); points on the last-scattering shell and overlaps per spot; energy and sea anisotropy under the Meissner–Penrose normalisation; brightest point against the sea for point energies ∝ M^p. |
| `ortak_kd.py` | Consequences of democratic Hawking emission over 2N sectors: (A) ΔN_eff bound on the share of late Hawking radiation in the next aeon; (B) Eddington-growth time for early quasars (UHZ1); (C) shift of M_* for primordial black holes; (D) democratic baryogenesis as a dark-matter source. |
| `sekil43.py` | Figure 1 (EN and TR): `python sekil43.py OUTDIR`. |

Run: `python hawking_nokta.py`, `python ortak_kd.py`.

Requirements: Python 3.9+, numpy, scipy, matplotlib.

Licence: MIT (see `LICENSE`). The paper itself is CC BY 4.0.
