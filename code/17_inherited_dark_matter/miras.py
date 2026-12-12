"""Miras ve ısıl karanlık madde: iki bileşenli çerçeve, doğrudan algılama ölçeklemesi, ısıl kesir,
kütleçekimsel algılama akısı ve güncellenmiş evrenden evrene denge.
Inherited and thermal dark matter: two-component framework, direct-detection rescaling, thermal fraction,
gravitational-detection flux and updated aeon-to-aeon steady state."""
import numpy as np, json
OMH2_DM = 0.120; R_OBS = 0.1200 / 0.02237          # Planck 2018
SV_TH = 2.2e-26                                     # cm^3/s, Steigman, Dasgupta & Beacom 2012 (m > 10 GeV)
SIG_LZ = 2.2e-48                                    # cm^2, LZ 2025 strongest SI limit (90% CL)
RHO_LOC = 0.3                                       # GeV/cm^3, conventional local density
V_LOC = 2.3e7                                       # cm/s, typical halo speed
M_PL_GEV = 1.22e19
def f_th(sv): return min(1.0, SV_TH / sv)          # thermal fraction of all dark matter
def sigma_max(F, sig_lim=SIG_LZ): return sig_lim / max(1e-30, 1 - F)   # allowed true cross section if (1-F) sigma < limit
def flux(m_gev, rho=RHO_LOC, v=V_LOC):             # particles per cm^2 per s
    return rho / m_gev * v
def kappa_needed(f, r_dm=1.0, r_b=0.9, R=R_OBS):  # R = kappa (r_dm R + r_b) + R_th, R_th = f R
    return (R - f * R) / (r_dm * R + r_b)
out = dict(R_obs=R_OBS)
out['thermal_fraction'] = {f'{s:.1e}': f_th(s) for s in (2.2e-26, 2.2e-25, 2.2e-24, 2.2e-23)}
out['sigma_true_max'] = {f'F={F}': sigma_max(F) for F in (0.0, 0.9, 0.99, 0.999)}
yr, m2 = 3.156e7, 1e4
out['grav_events_per_m2_per_yr'] = {lab: flux(m) * m2 * yr for lab, m in (('M_Pl', M_PL_GEV), ('0.1 M_Pl', 0.1 * M_PL_GEV), ('1e16 GeV', 1e16))}
out['kappa'] = {f'f_th={f}': {f'r_b={rb}': kappa_needed(f, 1.0, rb) for rb in (0.9, 0.1, 0.01)} for f in (0.0, 0.1, 0.5, 0.9)}
json.dump(out, open('miras.json', 'w'), indent=1); print(json.dumps(out, indent=1))
