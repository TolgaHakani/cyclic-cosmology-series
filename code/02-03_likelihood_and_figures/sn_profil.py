import numpy as np, sn_uyumu as S, sys
DS = sys.argv[1] if len(sys.argv) > 1 else 'pp'
from scipy.optimize import minimize
from multiprocessing import Pool
SNO = S.SN(0.01) if DS == 'pp' else S.DES(0.0)
def f(x, e):  # x = h, omb, omc, omega, phi ; eps fixed
    return S.chi2_tot(np.r_[x[:3], e, x[3:]], 'log', SNO, 2.0)
def _one(a):
    x0, e = a
    return minimize(f, x0, args=(e,), method='Nelder-Mead', options=dict(maxiter=2000, maxfev=2000, xatol=1e-6, fatol=1e-6))
EPS = (0.03, 0.1, 0.2, 0.35, 0.5, 0.75, 1.0, 1.3) if DS == 'pp' else (0.03, 0.1, 0.2, 0.5, 1.0)
jobs = [([0.675, 0.0222, 0.119, o, p], e) for e in EPS for o in (1.0, 2.0, 3.5, 6.0, 10.0) for p in (0.5, 1.4, 2.4)]
with Pool() as P: rs = P.map(_one, jobs)
out = {}
for (x0, e), r in zip(jobs, rs):
    if e not in out or r.fun < out[e].fun: out[e] = r
res = {}
for e in EPS:
    r = minimize(f, out[e].x, args=(e,), method='Nelder-Mead', options=dict(maxiter=6000, maxfev=6000, xatol=1e-8, fatol=1e-8))
    o, p = r.x[3:]
    res[e] = (r.fun, np.r_[r.x[:3], e, r.x[3:]])
    print(f"eps={e}: chi2={r.fun:.3f} om={o:.3f} ph={p:.3f} w0={-1+e*np.sin(p)**2:.3f} wa={-e*o*np.sin(2*p):.3f} h={r.x[0]:.4f}", flush=True)
np.save('sn_prof.npy' if DS == 'pp' else 'des_prof.npy', res, allow_pickle=True)
