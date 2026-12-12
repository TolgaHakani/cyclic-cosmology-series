"""Makale 44 (Makale 38 kodu, yeni Yp ile) / Paper 44 (Paper 38 code, new Yp) — radyon cekicisinin G(z) ongorusunun veriyle sinanmasi.
Model: hafif radyon, madde gudumlu (Damour-Nordtvedt) kacis (Makale 37). Carpisma sonrasi w_f = (q-1)/(q+1),
w(z) radyon denkleminden; genisleme icin G(z)/G0 = 1/(1-w(z)^2)  ->  delta(z) = w^2/(1-w^2), H -> H sqrt(1+delta).
BBN: S = sqrt(1+delta_BBN), delta_BBN = w_f^2/(1-w_f^2).  q = 1: LCDM.
Olabilirlik: Makale 24 (BAO + theta* + omega_c [+ SN] [+ SH0ES]) ve Y_p + D/H.
Kullanim: python3 gz.py <durum>   durum in {pp, pp_noomc, des, pp_shoes, pp_shoes_noomc}"""
import sys, os, json, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
LIK = '/home/claude/out'; sys.path[:0] = [LIK, '/home/claude/m14']
case = sys.argv[1] if len(sys.argv) > 1 else 'pp'
os.chdir(LIK); sys.argv = sys.argv[:1] + [LIK]
import notrino as N, sn_uyumu as S, veri_uyumu as V
from scipy.optimize import minimize
from scipy.integrate import solve_ivp
from scipy.interpolate import interp1d
N.MNU[0] = 0.06
Om, Or, OL = 0.31, 9.1e-5, 0.69
alpha = lambda p: np.tanh(p/np.sqrt(6))/np.sqrt(3)
def wtablo(q):
    wf = (q - 1)/(q + 1)
    if wf <= 0: return lambda lz: 0.0*lz
    def rhs(Nn, y):
        p, dp = y; rm, rr = 3*Om*np.exp(-3*Nn), 3*Or*np.exp(-4*Nn)
        H2 = (rm + rr + 3*OL)/(3 - dp**2/2); eps = (rm + 4/3*rr + H2*dp**2)/(2*H2)
        return [dp, -(3 - eps)*dp - rm/H2*alpha(p)]
    s = solve_ivp(rhs, [np.log(1e-12), 0], [np.sqrt(6)*np.arctanh(wf), 0.0], rtol=1e-10, atol=1e-13, dense_output=True)
    lz = np.linspace(0, np.log(1e12), 3000); w = np.tanh(s.sol(-lz)[0]/np.sqrt(6))
    return interp1d(lz, w, bounds_error=False, fill_value=(w[0], w[-1]))
_E = N.E; CUR = {'w': None}
def E(z, h, omb, omc, model, p):
    if model == 'gz':
        w = CUR['w'](np.log1p(z)); return _E(z, h, omb, omc, 'lcdm', ())*np.sqrt(1/(1 - w**2))
    return _E(z, h, omb, omc, model, p)
V.E = E; N.E = E
_f = V.f_de; V.f_de = lambda a, m, p: np.ones_like(a) if m == 'gz' else _f(a, m, p)
YP_OBS, S_YP = 0.2458, 0.0013  # LBT Yp Project IV (Aver et al. 2026)
DH_OBS, S_DH = 2.547, np.hypot(0.025, 0.06)
def bbn(omb, d):
    Sx = np.sqrt(1 + d); eta = 273.9*omb
    yp = 0.2470 + 0.0016*((eta - 6.127) + 100*(Sx - 1)); dh = 2.459*(6.127/(eta - 6*(Sx - 1)))**1.6
    return yp, dh, ((yp - YP_OBS)/S_YP)**2 + ((dh - DH_OBS)/S_DH)**2
ds = 'des' if case == 'des' else 'pp'; h0 = case.startswith('pp_shoes'); omcp = 'noomc' not in case
sn = S.SN(0.01) if ds == 'pp' else S.DES(0.0)
def chi2(t, q):
    h, omb, omc = t
    c = N.chi2([h, omb, omc], 'gz', sn) if q > 1 else N.chi2([h, omb, omc], 'lcdm', sn)
    if c >= 1e9 or not np.isfinite(c): return 1e10
    c -= ((omb - V.OMB_BBN)/V.S_OMB)**2
    wf = (q - 1)/(q + 1); c += bbn(omb, wf**2/(1 - wf**2))[2]
    if not omcp: c -= ((omc - N.OMC_CMB[0])/N.OMC_CMB[1])**2
    if h0: c += ((100*h - 73.18)/0.88)**2
    return c
QS = [1.0, 1.1, 1.2, 1.25, 1.3, 1.35, 1.4, 1.44, 1.5, 1.55, 1.6]
out = []; prev = [0.675, 0.0222, 0.118]
for q in QS:
    CUR['w'] = wtablo(q); best = None
    for s0 in (prev, [0.69, 0.0222, 0.12], [0.665, 0.0222, 0.117]):
        r = minimize(lambda t: chi2(t, q), s0, method='Nelder-Mead', options=dict(xatol=1e-7, fatol=1e-6, maxiter=1200, maxfev=1200))
        if best is None or r.fun < best.fun: best = r
    prev = list(best.x); wf = (q - 1)/(q + 1); yp, dh, cb = bbn(best.x[1], wf**2/(1 - wf**2))
    wr = float(CUR['w'](np.log(1100.0)))
    out.append(dict(case=case, q=q, w_f=wf, dG_BBN=wf**2/(1 - wf**2), dG_rek=wr**2/(1 - wr**2), chi2=float(best.fun),
                    x=[float(v) for v in best.x], Yp=yp, DH=dh, chi2_bbn=cb))
    print(case, q, round(best.fun, 3), np.round(best.x, 4), 'dG_BBN=%.3f dG_rek=%.3f Yp=%.4f DH=%.3f' % (wf**2/(1-wf**2), wr**2/(1-wr**2), yp, dh), flush=True)
json.dump(out, open(os.path.join(HERE, f'gz44_{case}.json'), 'w'), indent=1)
