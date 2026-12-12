"""Karşılıklı yapıştırma oyuncak modeli: önceki evrenden kalan toz, bu evrende w=-2/3 akışkanı olarak görünür.
Reciprocal-gluing toy model: surviving dust of the previous aeon appears here as a w=-2/3 fluid with
Omega_x = r Omega_m sqrt(Omega_L/Omega_r). Profil olabilirlik / profile likelihood for Omega_x (LCDM + x).
Veri / data: bilanco.py ile aynı (geometri, + büyüme) / same as Paper 20 (geometry, + growth)."""
import sys, os, json, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
LIK = sys.argv[1] if len(sys.argv) > 1 else '/home/claude/out'
P14 = sys.argv[2] if len(sys.argv) > 2 else '/home/claude/m14'
P12 = sys.argv[3] if len(sys.argv) > 3 else '/home/claude/m12'
sys.argv = sys.argv[:1] + [LIK]; sys.path[:0] = [LIK, P14, P12]; os.chdir(LIK)
import notrino as N, buyume as B, sn_uyumu as S, veri_uyumu as V
from scipy.optimize import minimize
from multiprocessing import Pool
N.MNU[0] = 0.06
_f = V.f_de
V.f_de = lambda a, model, p: np.ones_like(a) if model == 'x' else _f(a, model, p)
def E(z, h, omb, omc, model, p):
    a = 1.0 / (1.0 + z); Ox = p[0] if model == 'x' else 0.0
    om_m = (omb + omc) / h**2; rg = V.OMG_GAMMA / h**2
    rnu = N.rho_nu(a, N.MNU[0]) / h**2; rnu0 = N.rho_nu(1.0, N.MNU[0]) / h**2
    om_de = 1 - om_m - rg - rnu0 - Ox
    return np.sqrt(om_m * a**-3 + (rg + rnu) * a**-4 + Ox / a + om_de * V.f_de(a, model, p))
V.E = E; N.E = E
def bg(theta):
    h, omb, omc = theta[:3]; Ox = theta[3] if len(theta) > 3 else 0.0
    Om = (omb + omc) / h**2; Or = V.OMG_R / h**2; Od = 1 - Om - Or - Ox
    def E2(x):
        a = np.exp(x); return Or / a**4 + Om / a**3 + Ox / a + Od
    def dlnE(x, d=1e-5): return (np.log(E2(x + d)) - np.log(E2(x - d))) / (4 * d)
    return Om, E2, dlnE
B.bg = bg
def total(t, Ox, sn, growth):
    th = list(t) + [Ox]
    c = N.chi2(th, 'x', sn)
    if c >= 1e9 or not np.isfinite(c): return 1e10
    if growth:
        try: c1, c2 = B.chi2_growth(B.predict(tuple(th))); c += c1 + c2
        except Exception: return 1e10
    return c if np.isfinite(c) else 1e10
GRID = [0.0, 0.005, 0.01, 0.02, 0.03, 0.05, 0.08, 0.12]
def run(args):
    ds, growth = args
    sn = S.SN(0.01) if ds == 'pp' else S.DES(0.0)
    out = []; prev = [0.678, 0.0222, 0.1175]
    for Ox in GRID:
        best = None
        for s0 in (prev, [0.67, 0.0223, 0.118], [0.69, 0.0222, 0.117]):
            r = minimize(lambda t: total(t, Ox, sn, growth), s0, method='Nelder-Mead',
                         options=dict(xatol=1e-7, fatol=1e-6, maxiter=1500, maxfev=1500))
            if best is None or r.fun < best.fun: best = r
        prev = list(best.x); out.append((ds, growth, Ox, float(best.fun), [float(v) for v in best.x]))
        print(ds, growth, Ox, round(best.fun, 3), np.round(best.x, 4), flush=True)
    return out
if __name__ == '__main__':
    jobs = [(ds, g) for ds in ('pp', 'des') for g in (False, True)]
    with Pool(2) as P: R = [r for o in P.map(run, jobs, chunksize=1) for r in o]
    json.dump(dict(results=R, grid=GRID), open(os.path.join(HERE, 'ikilik.json'), 'w'), indent=1)
