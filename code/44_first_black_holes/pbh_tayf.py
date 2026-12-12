"""Paper 44 - can the series' primordial spectrum make supermassive PBH seeds?

Seed abundance: comoving density n of seeds of mass M today gives
    Omega_PBH = n M / rho_crit,  f_PBH = Omega_PBH / Omega_DM.
Formation fraction (Carr, Kohri, Sendouda & Yokoyama 2021, Eq. 6, h = 0.67,
g*i = 106.75, gamma = 0.2):
    beta = 7.06e-18 gamma^(-1/2) Omega_PBH (M / 1e15 g)^(1/2).
Gaussian threshold collapse: beta = erfc(delta_c / (sqrt(2) sigma)),
delta_c = 0.45, and in the radiation era sigma^2 = (16/81) P_R (horizon
smoothing), so the required curvature power is P_R = (81/16) sigma^2.
Horizon scale: M = 30 Msun (k / 2.9e5 Mpc^-1)^-2 (gamma = 0.2).
Series spectrum (Papers 4, 8, 9): P_R = A_s [1 + A_log cos(...)], A_s = 2.1e-9,
A_log <= 1e-2; mu-distortion bound P_R <~ 1e-4 for 1e4 Msun <~ M.
"""
import numpy as np
from scipy.special import erfcinv

MSUN_G = 1.989e33
RHO_CRIT = 2.775e11*0.674**2   # Msun/Mpc^3
OMEGA_DM, GAMMA = 0.264, 0.2
A_S, A_LOG = 2.1e-9, 1e-2

if __name__ == "__main__":
    print(f"rho_crit = {RHO_CRIT:.3g} Msun/Mpc^3")
    for M in (1e5, 1e6, 1e7):
        k = 2.9e5*np.sqrt(30/M)
        for n in (1e-4, 1e-3):
            Om = n*M/RHO_CRIT; f = Om/OMEGA_DM
            beta = 7.06e-18*GAMMA**-0.5*Om*np.sqrt(M*MSUN_G/1e15)
            sig = 0.45/(np.sqrt(2)*erfcinv(beta))
            PR = 81/16*sig**2
            print(f"M={M:.0e} Msun (k={k:.0f}/Mpc), n={n:.0e}/Mpc^3: f_PBH={f:.1e}, beta={beta:.1e}, "
                  f"P_R needed={PR:.3f} = {PR/(A_S*(1+A_LOG)):.1e} x series maximum")
