"""Makale 23 örnekleme / sampling: wCDM (sabit w) ortak olabilirlikte uyarlamalı Metropolis–Hastings.
Amaç: gelecek dalının olasılığı P(w<-1) ve fantom örneklerinde yırtılma niceliklerinin dağılımı.
Veri: Makale 20 ile aynı (DESI DR2 BAO + BBN + theta* + omega_c, Σmν=0.06 eV) + SN (Pantheon+ / DES-SN5YR) + büyüme (RSD + KiDS S8)."""
import sys, os, json, time, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
LIK = '/home/claude/out'; sys.path[:0] = [LIK, '/home/claude/m14', '/home/claude/m12']; os.chdir(LIK)
sys.argv = sys.argv[:1] + [LIK] + sys.argv[1:]
import notrino as N, buyume as B, sn_uyumu as S, veri_uyumu as V
from multiprocessing import Pool
N.MNU[0] = 0.06
def bg(theta):
    h, omb, omc = theta[:3]; p = tuple(theta[3:])
    Om = (omb + omc) / h**2; Or = V.OMG_R / h**2; Od = 1 - Om - Or
    def E2(x):
        a = np.exp(x); return Or / a**4 + Om / a**3 + Od * V.f_de(a, 'cpl', p)
    def dlnE(x, d=1e-5): return (np.log(E2(x + d)) - np.log(E2(x - d))) / (4 * d)
    return Om, E2, dlnE
B.bg = bg
def chi2(t, sn, growth=True):
    h, omb, omc, w = t
    if not (-2.0 < w < -0.5): return 1e10
    th = [h, omb, omc, w, 0.0]
    c = N.chi2(th, 'cpl', sn)
    if c >= 1e9 or not np.isfinite(c): return 1e10
    if growth:
        try: c1, c2 = B.chi2_growth(B.predict(tuple(th))); c += c1 + c2
        except Exception: return 1e10
    return c if np.isfinite(c) else 1e10
def chain(args):
    ds, seed, Nst = args
    rng = np.random.default_rng(seed); sn = S.SN(0.01) if ds == 'pp' else S.DES(0.0)
    x = np.array([0.675, 0.0222, 0.1175, -0.97]); c = chi2(x, sn)
    sc = np.array([0.006, 0.0004, 0.0012, 0.03]); cov = np.diag(sc**2)
    out = np.empty((Nst, 5)); acc = 0
    for i in range(Nst):
        if 600 <= i <= 4000 and i % 300 == 0:
            cov = np.cov(out[i // 2:i, :4].T) * 2.38**2 / 4 + np.diag((sc * 1e-3)**2)
        y = rng.multivariate_normal(x, cov); cy = chi2(y, sn)
        if np.log(rng.random()) < -0.5 * (cy - c): x, c = y, cy; acc += 1
        out[i, :4] = x; out[i, 4] = c
    return ds, seed, out, acc / Nst
if __name__ == '__main__':
    if len(sys.argv) > 2 and sys.argv[2] == 'time':
        sn = S.SN(0.01); t0 = time.time()
        for k in range(10): chi2([0.675, 0.0222, 0.1175, -0.97 + 0.01 * k], sn)
        print('per eval %.3f s' % ((time.time() - t0) / 10)); sys.exit()
    Nst = int(sys.argv[2]); tag = sys.argv[3]
    jobs = [('pp', 101 + int(tag), Nst), ('des', 202 + int(tag), Nst)]
    with Pool(2) as P: R = P.map(chain, jobs, chunksize=1)
    np.save(os.path.join(HERE, 'zincir_%s.npy' % tag), np.array(R, dtype=object), allow_pickle=True)
    for ds, s, o, a in R:
        b = o[len(o) // 3:]; print(ds, 'acc %.2f' % a, 'w = %.3f ± %.3f' % (b[:, 3].mean(), b[:, 3].std()), 'P(w<-1)=%.3f' % (b[:, 3] < -1).mean(), 'chi2min %.2f' % o[:, 4].min())
