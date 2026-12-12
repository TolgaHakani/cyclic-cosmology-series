"""Aynı veriye ΛCDM uyumu / LCDM fit to the same late-time data (DESI DR2 BAO + BBN + theta_* + SN)."""
import sys, os, numpy as np
sys.path.insert(0, sys.argv[1] if len(sys.argv) > 1 else '.'); os.chdir(sys.argv[1] if len(sys.argv) > 1 else '.')
import sn_uyumu as S
from scipy.optimize import minimize
out = {}
for lab, sn in [('pp', S.SN(0.01)), ('des', S.DES(0.0))]:
    r = minimize(lambda t: S.chi2_tot(t, 'lcdm', sn), [0.68, 0.0222, 0.118], method='Nelder-Mead',
                 options=dict(xatol=1e-7, fatol=1e-7, maxiter=4000))
    out[lab] = (r.x, r.fun); print(lab, r.x, r.fun)
np.save(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'lcdm_fit.npy'), out, allow_pickle=True)
