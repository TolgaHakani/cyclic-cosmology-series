"""Rejim ayrımı tahmini / regime-discrimination forecast (Asimov data).
Fiducial A (eps<2/3) and B (eps>2/3); fit each with the other regime; Delta chi^2_min.
Configs: 'now' (DR2 errors), 'desi' (DR2 x S), 'desi+euclid'. Always + theta*, BBN, Pantheon+ (shape)."""
import sys, os, numpy as np
sys.path.insert(0, '/home/claude/out'); sys.path.insert(0, '/home/claude/m9')
os.chdir('/home/claude/out')
import veri_uyumu as V, sn_uyumu as S
from bao_tahmin import euclid_errors
from scipy.optimize import minimize
from multiprocessing import Pool
C = V.C; EUC = euclid_errors(); SN = S.SN(0.01)

def obs(theta):
    h, omb, omc = theta[:3]; p = tuple(theta[3:])
    with np.errstate(all='ignore'):
        z, Ez, dm, rsg = V._grids(h, omb, omc, 'log', p)
    if not np.all(np.isfinite(dm)): return None
    lz = np.log1p; DMf = lambda zz: np.interp(lz(zz), V._X, dm)
    Ef = lambda zz: V.E(zz, h, omb, omc, 'log', p)
    rd = V.CAL_RD_F * np.interp(lz(V.z_drag(omb, omb + omc)), V._X, rsg)
    zb = V.BGS[0]; dv = (DMf(zb)**2 * zb * C / (100*h) / Ef(zb))**(1/3) / rd
    desi = [dv] + sum([[DMf(zz) / rd, C / (100*h) / Ef(zz) / rd] for zz, *_ in V.ANI], [])
    euc = sum([[DMf(zz) / rd, C / (100*h) / Ef(zz) / rd] for zz, *_ in EUC], [])
    zs = V.z_star(omb, omb + omc)
    th = V.CAL_TH_F * 100 * np.interp(lz(zs), V._X, rsg) / DMf(zs)
    mu = 5 * np.log10((1 + SN.zhel) * np.interp(SN.lz, V._X, dm)) + 25
    return np.array(desi), np.array(euc), th, omb, mu

def covs(S_DESI):
    cd = np.zeros((13, 13)); cd[0, 0] = (V.BGS[2] * S_DESI)**2
    for i, (z, dmv, sdm, dhv, sdh, r) in enumerate(V.ANI):
        a, b = 1 + 2*i, 2 + 2*i; sm, sh = sdm * S_DESI, sdh * S_DESI
        cd[a, a], cd[b, b], cd[a, b] = sm**2, sh**2, r * sm * sh; cd[b, a] = cd[a, b]
    return cd

class Mock:
    def __init__(self, fid, cfg, S_DESI=0.7, S_EUC=1.0):
        self.f = obs(fid); self.cfg = cfg
        s = 1.0 if cfg == 'now' else S_DESI
        self.Cdi = np.linalg.inv(covs(s))
        ce = np.zeros((8, 8))
        for i, (z, fM, fH, r, *_ ) in enumerate(EUC):
            a, b = 2*i, 2*i + 1; sm, sh = S_EUC * fM * self.f[1][a], S_EUC * fH * self.f[1][b]
            ce[a, a], ce[b, b], ce[a, b] = sm**2, sh**2, r * sm * sh; ce[b, a] = ce[a, b]
        self.Cei = np.linalg.inv(ce)
    def chi2(self, theta):
        h, omb, omc, e, om, ph = theta
        if not (0.5 < h < 0.9 and 0.015 < omb < 0.03 and 0.05 < omc < 0.2 and 0.5 <= om <= 20): return 1e10
        o = obs(theta)
        if o is None: return 1e10
        d = o[0] - self.f[0]; c = d @ self.Cdi @ d
        if self.cfg == 'desi+euclid':
            d = o[1] - self.f[1]; c += d @ self.Cei @ d
        c += ((o[2] - self.f[2]) / V.S_THETA)**2 + ((o[3] - self.f[3]) / V.S_OMB)**2
        r = o[4] - self.f[4]; Cr = SN.Ci @ r; c += r @ Cr - Cr.sum()**2 / SN.s0
        return c

FID = {'A': [0.6705, 0.02229, 0.1151, 0.10, 3.87, 2.544],      # Pantheon+ best fit (eps=0.10)
       'B': [0.6651, 0.02219, 0.1128, 1.00, 0.757, 0.433]}     # DES profile, eps=1.0

def fit(args):
    fidk, cfg, S_DESI = args[:3]; S_EUC = args[3] if len(args) > 3 else 1.0
    M = Mock(FID[fidk], cfg, S_DESI, S_EUC)
    other = (2/3, 4/3) if fidk == 'A' else (0.0, 2/3)
    def f(x):
        e = x[3]
        if not (other[0] <= e <= other[1]): return 1e10
        return M.chi2(x)
    best = None
    es = np.linspace(other[0] + 0.02, other[1] - 0.02, 4)
    for e0 in es:
        for om0 in (0.5, 0.8, 1.5, 3.0):
            for ph0 in (0.4, 1.2, 2.3):
                x0 = [FID[fidk][0], FID[fidk][1], FID[fidk][2], e0, om0, ph0]
                if f(x0) >= 1e9: continue
                r = minimize(f, x0, method='Nelder-Mead', options=dict(maxiter=1500, maxfev=1500, xatol=1e-5, fatol=1e-4))
                if best is None or r.fun < best.fun: best = r
    r = minimize(f, best.x, method='Nelder-Mead', options=dict(maxiter=4000, maxfev=4000, xatol=1e-7, fatol=1e-6))
    return fidk, cfg, S_DESI, S_EUC, r.fun, list(r.x)

if __name__ == '__main__':
    jobs = [('A','desi+euclid',0.3,0.43),('A','desi+euclid',0.15,0.21),('B','desi+euclid',0.15,0.21),('B','desi+euclid',0.05,0.07)]
    with Pool(2) as P: res = P.map(fit, jobs, chunksize=1)
    np.save('/home/claude/m9/ayirt2.npy', np.array(res, dtype=object), allow_pickle=True)
    for r in res: print(r[0], r[1], 'S_DESI=%.2f S_EUC=%.2f'%(r[2],r[3]), 'dchi2_min=%.2f' % r[4], np.round(r[5], 3))
