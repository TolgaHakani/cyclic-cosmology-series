"""Genel bilanço: hayaletsiz log-periyodik karanlık enerji ile ΛCDM'in ortak olabilirlikte karşılaştırılması.
Global assessment: ghost-free log-periodic dark energy vs LCDM in a joint likelihood.
Veri / data: DESI DR2 BAO + BBN + theta_* + SN (Pantheon+ / DES-SN5YR) + omega_c CMB prior, Σm_ν = 0.06 eV (Paper 14);
+ growth: SDSS RSD f·sigma8 + KiDS-Legacy S8 (Paper 12); + local H0: SH0ES 73.18±0.88 or CCHP 70.39±1.94 (Paper 13)."""
import sys, os, json, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
LIK = sys.argv[1] if len(sys.argv) > 1 else '/home/claude/out'
P14 = sys.argv[2] if len(sys.argv) > 2 else '/home/claude/m14'
P12 = sys.argv[3] if len(sys.argv) > 3 else '/home/claude/m12'
sys.argv = sys.argv[:1] + [LIK]
sys.path[:0] = [LIK, P14, P12]; os.chdir(LIK)
import notrino as N, buyume as B, sn_uyumu as S
from scipy.optimize import minimize
from multiprocessing import Pool
N.MNU[0] = 0.06
H0P = {'none': None, 'shoes': (73.18, 0.88), 'cchp': (70.39, 1.94)}
CASES = [('geo', False, 'none'), ('geo+growth', True, 'none'), ('geo+growth+SH0ES', True, 'shoes'), ('geo+growth+CCHP', True, 'cchp')]
def total(t, model, sn, growth, h0):
    if model == 'log' and (t[3] < 0 or t[3] > 4 / 3): return 1e10
    c = N.chi2(list(t), model, sn)
    if c >= 1e9: return 1e10
    th = tuple(t) if model == 'log' else tuple(t) + (0.0, 1.0, 0.0)
    if growth:
        try: c1, c2 = B.chi2_growth(B.predict(th)); c += c1 + c2
        except Exception: return 1e10
    if H0P[h0]: c += ((100 * t[0] - H0P[h0][0]) / H0P[h0][1])**2
    return c
def run(args):
    ds, model = args
    sn = S.SN(0.01) if ds == 'pp' else S.DES(0.0)
    fresh = [[0.681, 0.0222, 0.118]] if model == 'lcdm' else \
        [[0.672, 0.0224, 0.117, 0.32, 0.5, 0.46], [0.67, 0.0223, 0.117, 0.10, 3.87, 2.54], [0.674, 0.0223, 0.119, 0.10, 1.5, 1.26]]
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
    jobs = [(ds, m) for ds in ('pp', 'des') for m in ('log', 'lcdm')]
    with Pool(2) as P: R = [r for o in P.map(run, jobs, chunksize=1) for r in o]
    nsn = {'pp': S.SN(0.01).n, 'des': S.DES(0.0).n}
    json.dump(dict(results=R, n_sn=nsn), open(os.path.join(HERE, 'bilanco.json'), 'w'), indent=1)
