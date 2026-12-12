import sys, numpy as np
sys.path.insert(0, '/home/claude/out')
import os; os.chdir('/home/claude/out')
import sn_uyumu as S
from scipy.optimize import minimize
from multiprocessing import Pool
EPS = float(sys.argv[2]) if len(sys.argv) > 2 else 0.023
DS = sys.argv[1]
SNO = S.SN(0.01) if DS == 'pp' else S.DES(0.0)
OMS = [0.5, 0.75, 1.0, 1.5, 2.0, 2.5, 3.0, 4.0, 5.0, 6.0, 8.0]
def f(x, om):
    return S.chi2_tot(np.r_[x[:3], EPS, om, x[3] % np.pi], 'log', SNO, 2.0)
def one(a):
    om, ph = a
    r = minimize(f, [0.675, 0.0222, 0.118, ph], args=(om,), method='Nelder-Mead', options=dict(maxiter=1500, maxfev=1500, xatol=1e-6, fatol=1e-5))
    return om, r.fun, r.x
if __name__ == '__main__':
    jobs = [(om, ph) for om in OMS for ph in (0.3, 1.1, 1.9, 2.7)]
    with Pool(2) as p: R = p.map(one, jobs)
    best = {}
    for om, c, x in R:
        if om not in best or c < best[om][0]: best[om] = (c, x)
    np.save(f'/home/claude/m4/omprof_{DS}_{EPS}.npy', best, allow_pickle=True)
    for om in OMS: print(DS, EPS, om, round(best[om][0], 3), np.round(best[om][1], 4))
