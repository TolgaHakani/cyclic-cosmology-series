# Paper 41 — Universe–mirror pairs in nested bulks and the relative-time hypothesis (H41)

Code for: T. Hakani, *Universe–Mirror Pairs in Nested Bulks and the Relative-Time Hypothesis: Clock Rates that Vary from Pair to Pair, a Shared Cosmic Time and Where a Neighbouring Pair Can Hide*, Zenodo preprint (2026), doi:10.5281/zenodo.24859980

| File | What it does |
|---|---|
| `ic_ice_cozum.py` | Symbolic check that the nested 6D and 7D warped metrics solve the bulk Einstein equations (needs `sympy`). |
| `spektrum.py` | Lightest inter-pair graviton by shooting in ψ; compares with the two-well formula μ₁² = (256/π)(1+ω⁻³)e^(−5κd₁)κ² and α₁ = ω³. |
| `aki_atis.py` | Second method: shooting in the flux b⁵ψ′, stable for widely separated pairs. |
| `dogrulama.py` | Maximal-symmetry (locally AdS₆) check and a finite-difference cross-check. |
| `testler.py` | Eöt-Wash, ΔN_eff and gravitational-wave leakage tests. |
| `g_kayma.py` | Drifting clock ratios: Ġ/G and BBN bounds. |
| `gw_komsu.py` | Gravitational waves from neighbour-pair compact binaries (mass mapping, bands, IMBH bound). |
| `sekil41.py` | Figure 1 (EN and TR): `python sekil41.py OUTDIR`. |

Requirements: Python 3.9+, numpy, scipy, matplotlib, sympy.

Licence: MIT (see `LICENSE`). The paper itself is CC BY 4.0.
