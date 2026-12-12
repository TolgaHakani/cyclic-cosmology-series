"""Miras karanlık madde pürüzsüz mü? Yerel tohumların Poisson izokurvaturu: CMB ve Lyman-alfa sınırları.
Is inherited dark matter smooth? Poisson isocurvature of localized seeds: CMB and Lyman-alpha bounds.
Seeds of mass M carrying a fraction q of all dark matter: n = q rho_DM / M, P_S = q^2 / n = q M / rho_DM (white noise),
identical to the Poisson term of primordial black holes with f_PBH = q, M_PBH = M."""
import numpy as np, json
RHO_DM = 0.1200 * 2.775e11          # M_sun / Mpc^3 (comoving), Omega_c h^2 * rho_crit/h^2
DR = 2.1e-9                         # adiabatic Delta^2_R
def qM_cmb(k=0.1, beta=0.61):       # Planck 2018 TT+lowE, general CDI, 95% CL at k_high (Table 14): 100 beta < 61
    return 2 * np.pi**2 * (beta / (1 - beta)) * DR * RHO_DM / k**3
QM_LYA = 60.0                       # Murgia et al. 2019, 2 sigma with reionization prior
QM_LYA_CONS = 170.0                 # conservative flat prior
def spacing(q, M): return (M / (q * RHO_DM))**(1 / 3)     # comoving Mpc
out = dict(rho_DM=RHO_DM, qM_cmb=qM_cmb(), qM_lya=QM_LYA, qM_lya_cons=QM_LYA_CONS)
masses = {'stellar remnant (1 Msun)': 1.0, 'globular cluster (1e5)': 1e5, 'dwarf galaxy (1e9)': 1e9,
          'Milky-Way halo (1e12)': 1e12, 'group (1e13)': 1e13, 'cluster (1e15)': 1e15}
out['q_max'] = {k: dict(cmb=min(1, qM_cmb() / M), lya=min(1, QM_LYA / M), lya_cons=min(1, QM_LYA_CONS / M)) for k, M in masses.items()}
out['M_max_if_q1'] = dict(cmb=qM_cmb(), lya=QM_LYA, lya_cons=QM_LYA_CONS)
out['spacing_kpc_at_q1_M60'] = 1e3 * spacing(1.0, 60.0)
json.dump(out, open('tohum.json', 'w'), indent=1); print(json.dumps(out, indent=1))
