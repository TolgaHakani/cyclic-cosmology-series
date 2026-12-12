"""Hakani Hipotezi (konformal birikme): birikme yasası, konformal kopuş ölçeği, evrenden evrene denge.
Hakani Hypothesis (conformal accumulation): accumulation law, conformal detachment scale, aeon-to-aeon steady state."""
import numpy as np, json
KT0 = 2.3487e-4                      # eV, k_B T_CMB today
R_OBS = 0.1200 / 0.02237             # Omega_c h^2 / Omega_b h^2 (Planck 2018) = 5.36
# (1) konformal kopuş: m a = k T0  ->  a_d = k T0 / m  (photon conformal energy is constant)
masses = {'X/Y bosonu (GUT)': 1e25, 'gluino / skuark (~2 TeV)': 2e12, 'WIMP / nötralino (100 GeV)': 1e11,
          'ağır steril nötrino (Boyle, 4.8e8 GeV)': 4.8e17, 'manyetik monopol (1e16 GeV)': 1e25 * 1e0,
          'proton': 9.383e8, 'elektron': 5.11e5, 'keV steril nötrino': 7e3, 'nötrino (0.05 eV)': 0.05,
          'QCD aksiyonu (1e-5 eV)': 1e-5, 'QCD aksiyonu (1e-6 eV)': 1e-6, 'ultra hafif aksiyon (1e-22 eV)': 1e-22}
det = {k: KT0 / m for k, m in masses.items()}
# (2) denge / steady state: R_{n+1} = kappa (r_dm R_n + r_b); fixed point R* = kappa r_b / (1 - kappa r_dm), stable iff kappa r_dm < 1
def kappa_needed(r_dm, r_b, R=R_OBS): return R / (r_dm * R + r_b)
grid = {f'r_dm={rd}': {f'r_b={rb}': kappa_needed(rd, rb) for rb in (0.001, 0.01, 0.1, 0.5, 0.9, 0.99)} for rd in (1.0, 0.9, 0.5)}
out = dict(R_obs=R_OBS, detachment_a=det, kappa_needed=grid)
json.dump(out, open('birikme.json', 'w'), indent=1, ensure_ascii=False)
for k, a in det.items(): print('%-40s a_d = %.2e   z_d = %.2e' % (k, a, 1 / a - 1))
print('R_obs = %.3f' % R_OBS)
for rd, d in grid.items(): print(rd, {k: round(v, 4) for k, v in d.items()})
