"""Karşılaştırma modelleri / comparison models: CPL w(a)=w0+wa(1-a), serbest (free) ve hayaletsiz (ghost-free: w0>=-1, w0+wa>=-1).
bilanco.py ile aynı olabilirlik / same likelihood as bilanco.py."""
import sys, os, json, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
LIK = sys.argv[1] if len(sys.argv) > 1 else '/home/claude/out'
P14 = sys.argv[2] if len(sys.argv) > 2 else '/home/claude/m14'
P12 = sys.argv[3] if len(sys.argv) > 3 else '/home/claude/m12'
sys.argv = sys.argv[:1] + [LIK]
sys.path[:0] = [LIK, P14, P12]; os.chdir(LIK)
import notrino as N, buyume as B, sn_uyumu as S, veri_uyumu as V
from scipy.optimize import minimize
from multiprocessing import Pool
N.MNU[0] = 0.06
def bg(theta):                                   # büyüme için genel arka plan / generic background for growth
    h, omb, omc = theta[:3]; p = tuple(theta[3:])
    model = 'cpl' if len(p) == 2 else ('log' if len(p) == 3 and p[0] > 0 else 'lcdm')
    Om = (omb + omc) / h**2; Or = V.OMG_R / h**2; Od = 1 - Om - Or
    def E2(x):
        a = np.exp(x); return Or / a**4 + Om / a**3 + Od * V.f_de(a, model, p)
    def dlnE(x, d=1e-5): return (np.log(E2(x + d)) - np.log(E2(x - d))) / (4 * d)
    return Om, E2, dlnE
B.bg = bg
H0P = {'none': None, 'shoes': (73.18, 0.88), 'cchp': (70.39, 1.94)}
CASES = [('geo', False, 'none'), ('geo+growth', True, 'none'), ('geo+growth+SH0ES', True, 'shoes'), ('geo+growth+CCHP', True, 'cchp')]
def total(t, model, sn, growth, h0):
    w0, wa = t[3], t[4]
    if model == 'cplgf' and (w0 < -1 or w0 + wa < -1): return 1e10
    c = N.chi2(list(t), 'cpl', sn)
    if c >= 1e9: return 1e10
    if growth:
        try: c1, c2 = B.chi2_growth(B.predict(tuple(t))); c += c1 + c2
        except Exception: return 1e10
    if not np.isfinite(c): return 1e10
    if H0P[h0]: c += ((100 * t[0] - H0P[h0][0]) / H0P[h0][1])**2
    return c
def run(args):
    ds, model = args
    sn = S.SN(0.01) if ds == 'pp' else S.DES(0.0)
    fresh = [[0.665, 0.0222, 0.118, -0.8, -0.6], [0.675, 0.0222, 0.118, -0.95, -0.1]] if model == 'cpl' else \
            [[0.672, 0.0222, 0.118, -0.9, 0.0], [0.67, 0.0222, 0.118, -0.75, -0.2], [0.678, 0.0222, 0.118, -0.98, -0.01]]
    out = []; prev = None
    for name, g, h in CASES:
        best = None
        for s0 in ([prev] if prev else []) + fresh:
            r = minimize(lambda t: total(t, model, sn, g, h), s0, method='Nelder-Mead',
                         options=dict(xatol=1e-7, fatol=1e-6, maxiter=3000, maxfev=3000))
            if best is None or r.fun < best.fun: best = r
        prev = list(best.x); out.append((ds, model, name, float(best.fun), [float(v) for v in best.x]))
        print(ds, model, name, round(best.fun, 3), np.round(best.x, 4), flush=True)
    return out
if __name__ == '__main__':
    jobs = [(ds, m) for ds in ('pp', 'des') for m in ('cpl', 'cplgf')]
    with Pool(4) as P: R = [r for o in P.map(run, jobs, chunksize=1) for r in o]
    json.dump(dict(results=R), open(os.path.join(HERE, 'bilanco_cpl.json'), 'w'), indent=1)
