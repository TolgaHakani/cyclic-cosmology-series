"""Sönümlü genlik modeli için MCMC / MCMC for the decaying-amplitude model (uniform priors).
theta = (h, omb, omc, eps0, omega, phi, gamma); eps0~U[0,4/3], omega~U[0.5,20], phi~U[0,pi), gamma~U[0,1]."""
import sys, os, numpy as np
sys.path.insert(0, '/home/claude/out'); sys.path.insert(0, '/home/claude/m8'); os.chdir('/home/claude/out')
import veri_uyumu as V, sn_uyumu as S
from sonum import F
from multiprocessing import Pool
_f = V.f_de
def f_de(a, model, p):
    if model == 'logd':
        e0, om, ph, g = p
        with np.errstate(all='ignore'):
            return np.exp(-3 * F(np.log(a), e0, om, ph, g))
    return _f(a, model, p)
V.f_de = f_de
GMAX = 1.0
def logL(th, sn):
    th = np.array(th, float); th[5] = th[5] % np.pi
    if not (0 <= th[3] <= 4/3 and 0.5 <= th[4] <= 20 and 0 <= th[6] <= GMAX): return -np.inf, th
    c = S.chi2_tot(th, 'logd', sn)
    return (-0.5 * c if c < 1e9 else -np.inf), th
def chain(args):
    ds, x0, seed, N = args
    rng = np.random.default_rng(seed); sn = S.SN(0.01) if ds == 'pp' else S.DES(0.0)
    x = np.array(x0, float); L, x = logL(x, sn)
    sc = np.array([0.004, 0.0004, 0.0015, 0.05, 0.4, 0.15, 0.1]); cov = np.diag(sc**2)
    out = np.empty((N, 8)); acc = 0
    for i in range(N):
        if 4000 <= i <= 30000 and i % 2000 == 0:
            cov = np.cov(out[i // 2:i, :7].T) * 2.38**2 / 7 + np.diag((sc * 1e-3)**2)
        y = rng.multivariate_normal(x, cov); Ly, y = logL(y, sn)
        if np.log(rng.random()) < Ly - L: x, L = y, Ly; acc += 1
        out[i, :7] = x; out[i, 7] = -2 * L
    return ds, seed, out, acc / N
if __name__ == '__main__':
    N = int(sys.argv[1])
    st = {'pp': ([0.6705, 0.02229, 0.1151, 0.10, 3.87, 2.544, 0.05], [0.6705, 0.02222, 0.1153, 0.5, 0.6, 0.49, 0.6]),
          'des': ([0.6705, 0.02224, 0.1156, 0.10, 2.23, 1.489, 0.05], [0.6677, 0.02223, 0.1146, 0.5, 1.0, 0.594, 0.6])}
    jobs = [(ds, x0, 21 + 5 * k + (0 if ds == 'pp' else 50), N) for ds in ('pp', 'des') for k, x0 in enumerate(st[ds])]
    with Pool(2) as P: res = P.map(chain, jobs, chunksize=1)
    np.save('/home/claude/m8/chains_d.npy', np.array(res, dtype=object), allow_pickle=True)
    for ds, s, o, a in res:
        b = o[N // 4:]
        print(ds, s, 'acc=%.2f' % a, 'eps0 med %.3f' % np.median(b[:, 3]), 'gamma med %.3f 95%% %.3f' % (np.median(b[:, 6]), np.percentile(b[:, 6], 95)), 'chi2min %.2f' % o[:, 7].min())
