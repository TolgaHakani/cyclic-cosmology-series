"""Basit uyarlamalı Metropolis–Hastings / simple adaptive Metropolis-Hastings (no emcee available).
Priors: h,omb,omc as in Paper 2; eps ~ U[0,4/3] (folding bound, Paper 3); omega ~ U[0.5,20]; phi ~ U[0,pi)."""
import sys, os, numpy as np
sys.path.insert(0, '/home/claude/out'); os.chdir('/home/claude/out')
import sn_uyumu as S
from multiprocessing import Pool
EMAX = 4 / 3

def logL(th, sn):
    th = np.array(th, float); th[5] = th[5] % np.pi
    if th[3] < 0 or th[3] > EMAX: return -np.inf, th
    c = S.chi2_tot(th, 'log', sn, EMAX)
    return (-0.5 * c - np.log(th[4]) if c < 1e9 else -np.inf), th

def chain(args):
    ds, x0, seed, N = args
    rng = np.random.default_rng(seed)
    sn = S.SN(0.01) if ds == 'pp' else S.DES(0.0)
    x = np.array(x0, float); L, x = logL(x, sn)
    sc = np.array([0.004, 0.0004, 0.0015, 0.08, 0.3, 0.15])
    cov = np.diag(sc**2); out = np.empty((N, 7)); acc = 0
    for i in range(N):
        if i >= 4000 and i <= 30000 and i % 2000 == 0:
            cov = np.cov(out[i // 2:i, :6].T) * 2.38**2 / 6 + np.diag((sc * 1e-3)**2)
        y = rng.multivariate_normal(x, cov)
        Ly, y = logL(y, sn)
        if np.log(rng.random()) < Ly - L:
            x, L = y, Ly; acc += 1
        out[i, :6] = x; out[i, 6] = -2 * L - 2*np.log(x[4])
    return ds, seed, out, acc / N

if __name__ == '__main__':
    N = int(sys.argv[1]) if len(sys.argv) > 1 else 80000
    import numpy as _n
    A={d:_n.load('/home/claude/hiz/allprof_%s.npy'%d,allow_pickle=True).item() for d in ('pp','des')}
    st = {'pp': [list(A['pp'][e][1]) for e in (0.1,0.35,0.8,1.2)], 'des': [list(A['des'][e][1]) for e in (0.1,0.5,0.8,1.2)]}
    _st_old = {'pp': ([0.6705, 0.02229, 0.1151, 0.10, 3.87, 2.544], [0.6705, 0.02222, 0.1153, 1.0, 0.5, 0.361]),
          'des': ([0.6705, 0.02224, 0.1156, 0.10, 2.23, 1.489], [0.6651, 0.02219, 0.1128, 1.0, 0.757, 0.433])}
    jobs = [(ds, x0, 11 + 7 * k + (0 if ds == 'pp' else 100), N) for ds in ('pp', 'des') for k, x0 in enumerate(st[ds])]
    with Pool(2) as P:
        res = P.map(chain, jobs, chunksize=1)
    np.save('/home/claude/hiz/chains_logom4.npy', np.array(res, dtype=object), allow_pickle=True)
    for ds, s, o, a in res:
        b = o[N // 4:]
        print(ds, s, 'acc=%.2f' % a, 'eps mean %.3f' % b[:, 3].mean(), 'P(eps>2/3)=%.2f' % (b[:, 3] > 2 / 3).mean(), 'chi2min %.2f' % o[:, 6].min())
