"""Tasarım kapasitesi hesapları / design-capacity computations.
1) Concentration of the spectrum estimator (chi2_N/N) vs bound 2exp(-N t^2/8)
2) Mutual information I(lnA; lnAhat) for uniform prior: exact numeric vs asymptotic formula
3) Cosmic-variance Fisher for (lnA, n_s) with C_l ∝ A (l/l*)^(n_s-1) (toy, no transfer function)
4) Design capacity in bits for amplitude and tilt, and for eps via n_s(eps) of Paper 4
"""
import numpy as np, warnings
warnings.filterwarnings('ignore')
from scipy import stats, integrate
rng = np.random.default_rng(7)
LOG2 = np.log(2)
out = {}
# 1) concentration
conc = []
for N in (10, 100, 1000, 10000):
    for t in (0.1, 0.3, 0.5):
        M = 200000
        x = rng.chisquare(N, M) / N
        emp = np.mean(np.abs(x - 1) >= t)
        # exact tail from chi2 distribution
        exact = stats.chi2.sf(N * (1 + t), N) + stats.chi2.cdf(N * (1 - t), N)
        conc.append((N, t, emp, exact, min(1, 2 * np.exp(-N * t**2 / 8))))
out['conc'] = conc
print('N t  empirical  exact  bound')
for r in conc: print('%6d %.1f  %.3e  %.3e  %.3e' % r)

# 2) MI of amplitude channel: theta = lnA ~ U[0,D]; observed y = ln(chi2_N/N) + theta (exact law)
def mi_exact(N, D, ny=4000):
    # density of noise e = ln(chi2_N/N): p(e) = chi2.pdf(N e^e) * N e^e
    lo, hi = -12 / np.sqrt(N) - 0.5, 12 / np.sqrt(N) + 0.5
    e = np.linspace(lo, hi, 6001); pe = stats.chi2.pdf(N * np.exp(e), N) * N * np.exp(e); pe /= np.trapezoid(pe, e)
    h_noise = -np.trapezoid(np.where(pe > 0, pe * np.log(pe), 0), e)
    y = np.linspace(lo, D + hi, ny)
    # p(y) = (1/D) * int_0^D p_e(y - th) dth = (1/D)[F_e(y) - F_e(y-D)]
    Fe = np.concatenate([[0], np.cumsum(0.5 * (pe[1:] + pe[:-1]) * np.diff(e))])
    F = lambda v: np.interp(v, e, Fe, left=0, right=1)
    py = (F(y) - F(y - D)) / D
    h_y = -np.trapezoid(np.where(py > 0, py * np.log(py), 0), y)
    return (h_y - h_noise) / LOG2

def mi_asym(N, D, p=1, fisher_per_mode=0.5):
    # Clarke-Barron: (p/2) log2(N/(2 pi e)) + log2( int sqrt(det f) )
    return 0.5 * p * np.log2(N / (2 * np.pi * np.e)) + np.log2(D * np.sqrt(fisher_per_mode))

mi = []
D = 2 * np.log(100.0)   # Q from 1e-6 to 1e-4 -> power ∝ Q^2 spans factor 1e4 -> Delta lnA = 9.21
for N in (10, 100, 1000, 10000, 100000):
    mi.append((N, mi_exact(N, D), mi_asym(N, D)))
out['mi'] = mi
print('\nN  I_exact[bits]  I_asym[bits]')
for r in mi: print('%7d  %.3f  %.3f' % r)

# 3) Fisher for (lnA, ns), cosmic variance, l=2..lmax, full sky
def fisher(lmax, lstar=None):
    l = np.arange(2, lmax + 1); w = (2 * l + 1) / 2.0
    if lstar is None:
        lstar = np.exp(np.sum(w * np.log(l)) / np.sum(w))   # decorrelating pivot
    d1 = np.ones_like(l, float); d2 = np.log(l / lstar)
    F = np.array([[np.sum(w * d1 * d1), np.sum(w * d1 * d2)], [np.sum(w * d2 * d1), np.sum(w * d2 * d2)]])
    return F, lstar, np.sum(2 * l + 1)
res3 = []
for lmax in (30, 500, 2500, 5000):
    F, ls, Nm = fisher(lmax)
    cov = np.linalg.inv(F)
    res3.append((lmax, Nm, ls, np.sqrt(cov[0, 0]), np.sqrt(cov[1, 1])))
out['fisher'] = res3
print('\nlmax  Nmodes  l*  sigma(lnA)  sigma(ns)')
for r in res3: print('%5d %9d %7.1f  %.2e  %.2e' % r)

# 4) design capacity (bits) for (lnA, ns) box and for eps via ns(eps)
def cap2(lmax, DlnA=D, Dns=0.1):
    F, ls, Nm = fisher(lmax)
    return np.log2(DlnA * Dns * np.sqrt(np.linalg.det(F))) - np.log2(2 * np.pi * np.e)
def cap_eps(lmax, emax=0.4/6.3):   # eps range mapping to n_s in [0.9, 1.0]
    F, ls, Nm = fisher(lmax)
    Fns = F[1, 1] - F[0, 1]**2 / F[0, 0]          # marginalised over amplitude
    e = np.linspace(0, emax, 20001)
    dns = 6 * 4 / (4 - 3 * e)**2                   # |d n_s / d eps|, n_s - 1 = -6 eps/(4-3 eps)
    return np.log2(np.trapezoid(np.sqrt(Fns) * dns, e)) - 0.5 * np.log2(2 * np.pi * np.e)
res4 = [(lmax, cap2(lmax), cap_eps(lmax)) for lmax in (30, 500, 2500, 5000)]
out['cap'] = res4
print('\nlmax  C(lnA,ns)[bits]  C(eps via tilt)[bits]')
for r in res4: print('%5d  %.2f  %.2f' % r)
# planck-like realistic sigma(ns)=0.0042 -> eps capacity
s = 0.0042; e = np.linspace(0, 0.4/6.3, 20001); dns = 24 / (4 - 3 * e)**2
print('\nPlanck-realistic eps capacity: %.2f bits' % (np.log2(np.trapezoid(dns / s, e)) - 0.5 * np.log2(2 * np.pi * np.e)))
print('check n_s(eps_max)=%.4f' % (1-6*(0.4/6.3)/(4-3*0.4/6.3)))
out['planck_eps_bits'] = np.log2(np.trapezoid(dns / s, e)) - 0.5 * np.log2(2 * np.pi * np.e)
np.save('tasarim_sonuc.npy', out, allow_pickle=True)
