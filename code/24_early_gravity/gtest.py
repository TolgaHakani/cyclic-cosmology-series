"""Makale 24: Başlangıçta kütle çekimi daha mı güçlüydü? / Was gravity stronger at the beginning?
G(z) = G0 [1 + δ f(z)], f = 0.5[1 + tanh((ln(1+z) - ln(1+z_t))/0.3)].
Pencereler / windows: 'bbn' (yalnızca BBN, z_t > 1e7) ve 'erken' (z_t = 300: BBN + rekombinasyon, sonra G0'a döner).
BBN: Y_p ve D/H uydurma formülleri (Kneller–Steigman), PRIMAT standart değerlerine kalibre; S = sqrt(1+δ).
Olabilirlik: Makale 20 geometrisi (BAO + θ* + ω_c), BBN ω_b önceliği yerine Y_p + D/H; + SN; isteğe bağlı SH0ES."""
import sys, os, json, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
LIK = '/home/claude/out'; sys.path[:0] = [LIK, '/home/claude/m14']; os.chdir(LIK)
sys.argv = sys.argv[:1] + [LIK] + sys.argv[1:]
import notrino as N, sn_uyumu as S, veri_uyumu as V
from scipy.optimize import minimize
from multiprocessing import Pool
N.MNU[0] = 0.06
ZT = {'bbn': 1e9, 'erken': 300.0}
def fG(z, zt): return 0.5 * (1 + np.tanh((np.log1p(z) - np.log1p(zt)) / 0.3))
_E = N.E
def E(z, h, omb, omc, model, p):
    if model == 'g':
        d, zt = p; return _E(z, h, omb, omc, 'lcdm', ()) * np.sqrt(1 + d * fG(z, zt))
    return _E(z, h, omb, omc, model, p)
V.E = E; N.E = E
_f = V.f_de; V.f_de = lambda a, m, p: np.ones_like(a) if m == 'g' else _f(a, m, p)
YP_OBS, S_YP = 0.245, 0.003                      # PDG 2024
DH_OBS, S_DH = 2.547, np.hypot(0.025, 0.06)      # Cooke+2018, + kuramsal / theory
def bbn(omb, d):
    Sx = np.sqrt(1 + d); eta = 273.9 * omb
    yp = 0.2470 + 0.0016 * ((eta - 6.127) + 100 * (Sx - 1))
    dh = 2.459 * (6.127 / (eta - 6 * (Sx - 1)))**1.6
    return yp, dh, ((yp - YP_OBS) / S_YP)**2 + ((dh - DH_OBS) / S_DH)**2
def chi2(t, d, win, sn, h0, omcp=True):
    h, omb, omc = t
    th = [h, omb, omc, d, ZT[win]]
    c = N.chi2(th, 'g', sn) if win != 'bbn' else N.chi2([h, omb, omc], 'lcdm', sn)
    if c >= 1e9 or not np.isfinite(c): return 1e10
    c -= ((omb - V.OMB_BBN) / V.S_OMB)**2        # BBN ω_b önceliğini çıkar / remove ω_b prior
    c += bbn(omb, d)[2]
    if not omcp: c -= ((omc - N.OMC_CMB[0]) / N.OMC_CMB[1])**2
    if h0: c += ((100 * h - 73.18) / 0.88)**2
    return c
GRIDS = {'bbn': [-0.10, -0.08, -0.06, -0.04, -0.02, 0.0, 0.02, 0.04, 0.06, 0.08, 0.10],
         'erken': [-0.03, -0.02, -0.01, 0.0, 0.01, 0.02, 0.03, 0.04, 0.05, 0.06]}
CASES = [('pp', 'bbn', False), ('pp', 'erken', False), ('des', 'erken', False), ('pp', 'erken', True)]
def run(case):
    ds, win, h0 = case[:3]; omcp = case[3] if len(case) > 3 else True; sn = S.SN(0.01) if ds == 'pp' else S.DES(0.0)
    out = []; prev = [0.675, 0.0222, 0.118]
    for d in GRIDS[win]:
        best = None
        for s0 in (prev, [0.69, 0.0222, 0.12], [0.665, 0.0222, 0.117]):
            r = minimize(lambda t: chi2(t, d, win, sn, h0, omcp), s0, method='Nelder-Mead', options=dict(xatol=1e-7, fatol=1e-6, maxiter=1200, maxfev=1200))
            if best is None or r.fun < best.fun: best = r
        prev = list(best.x); yp, dh, cb = bbn(best.x[1], d)
        out.append(dict(ds=ds, win=win, shoes=h0, omc_prior=omcp, delta=d, chi2=float(best.fun), x=[float(v) for v in best.x], Yp=yp, DH=dh, chi2_bbn=cb))
        print(ds, win, h0, d, round(best.fun, 3), np.round(best.x, 4), 'Yp=%.4f DH=%.3f' % (yp, dh), flush=True)
    return out
if __name__ == '__main__':
    if len(sys.argv) > 2 and sys.argv[2] == 'ek':
        with Pool(2) as P: R = [r for o in P.map(run, [('pp', 'erken', False, False), ('des', 'erken', True)], chunksize=1) for r in o]
        json.dump(R, open(os.path.join(HERE, 'gtest_ek.json'), 'w'), indent=1)
    else:
        with Pool(2) as P: R = [r for o in P.map(run, CASES, chunksize=1) for r in o]
        json.dump(R, open(os.path.join(HERE, 'gtest.json'), 'w'), indent=1)
