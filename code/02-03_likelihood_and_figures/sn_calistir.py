import numpy as np, sn_uyumu as S, veri_uyumu as V, sys
from scipy.optimize import minimize
from multiprocessing import Pool
ZMIN = float(sys.argv[1]) if len(sys.argv) > 1 else 0.01
DS = sys.argv[2] if len(sys.argv) > 2 else 'pp'
SNO = S.SN(ZMIN) if DS == 'pp' else S.DES(ZMIN)
NM = dict(method="Nelder-Mead")
def _one(a):
    x0, model, emax = a
    return minimize(S.chi2_tot, x0, args=(model, SNO, emax), options=dict(maxiter=2500, maxfev=3000, xatol=1e-6, fatol=1e-6), **NM)
def fit(model, starts, emax=1.0):
    with Pool() as P: rs = P.map(_one, [(x0, model, emax) for x0 in starts])
    b = min(rs, key=lambda r: r.fun)
    for _ in range(2):
        b = minimize(S.chi2_tot, b.x, args=(model, SNO, emax), options=dict(maxiter=8000, maxfev=10000, xatol=1e-9, fatol=1e-9), **NM)
    return b
base = [0.68, 0.0222, 0.118]
R = {'lcdm': fit('lcdm', [base, [0.66, 0.0222, 0.12], [0.70, 0.0222, 0.115]])}
R['cpl'] = fit('cpl', [base + [a, b] for a in (-0.95, -0.8, -0.5) for b in (-1.5, -0.6, 0.0)])
starts = lambda e: [base + [x, o, p] for x in (0.9 * e,) for o in (0.8, 1.4, 3.0, 8.0) for p in (0.4, 0.9, 1.6, 2.4)]
emaxs = ((0.1, 0.3, 0.6, 1.0, 1.3) if DS == 'pp' else (0.3, 1.3)) if ZMIN < 0.05 else (1.0,)
prof = {e: fit('log', starts(e), e) for e in emaxs}
R['log'] = min(prof.values(), key=lambda r: r.fun)
N = V.N_DATA + SNO.n
k = {'lcdm': 3, 'cpl': 5, 'log': 6}
print(f"zmin={ZMIN} N_SN={SNO.n} N={N}")
for m in R:
    r = R[m]; c = r.fun
    print(f"{m:5s} chi2={c:.3f} d={c-R['lcdm'].fun:+.3f} AIC={c+2*k[m]:.3f} BIC={c+k[m]*np.log(N):.3f} h={r.x[0]:.4f} Om={(r.x[1]+r.x[2])/r.x[0]**2:.4f} p={np.round(r.x[3:],4)}")
for e, r in prof.items():
    ee, o, p = r.x[3:]
    print(f"eps<={e}: chi2={r.fun:.3f} eps={ee:.3f} om={o:.3f} ph={p:.3f} w0={-1+ee*np.sin(p)**2:.3f} wa={-ee*o*np.sin(2*p):.3f} h={r.x[0]:.4f}")
np.save(f'sn_R_{ZMIN}.npy' if DS == 'pp' else f'des_R_{ZMIN}.npy', {'R': {m: R[m].x for m in R}, 'chi': {m: R[m].fun for m in R}, 'prof': {e: (r.fun, r.x) for e, r in prof.items()}, 'N': N, 'nsn': SNO.n}, allow_pickle=True)
