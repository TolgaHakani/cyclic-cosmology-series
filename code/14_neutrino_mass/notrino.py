"""Nötrino kütlesi ve hayaletsiz log-periyodik karanlık enerji / neutrino mass and ghost-free log-periodic dark energy.
Üç dejenere kütleli nötrino (Fermi-Dirac), etkin negatif kütle uzantısı (Elbers vd. 2025): rho(-m) = 2 rho(0) - rho(|m|).
Veri / data: DESI DR2 BAO + BBN + theta_* + SN (dizinin olabilirliği) + sıkıştırılmış CMB önseli omega_c = 0.1200 +- 0.0012."""
import sys, os, json, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
LIK = sys.argv[1] if len(sys.argv) > 1 else '.'
sys.path.insert(0, LIK); os.chdir(LIK)
import veri_uyumu as V
from scipy.integrate import quad
from scipy.optimize import minimize

TNU = 1.6765e-4 * (V.NEFF / 3) ** 0.25          # eV, neutrino temperature today (Neff-scaled)
OMG_NU1 = V.OMG_GAMMA * 0.2271 * V.NEFF / 3      # one massless species
_Y = np.logspace(-4, 5, 2000)
_den = quad(lambda q: q**3 / (np.exp(q) + 1), 0, 60)[0]
_F = np.array([quad(lambda q: q**2 * np.sqrt(q * q + y * y) / (np.exp(q) + 1), 0, 60 + y * 0)[0] / _den for y in _Y])
def Fnu(y):           # rho(m)/rho(0) for one species, y = m a / T_nu0
    return np.interp(np.log(y), np.log(_Y), _F, left=1.0, right=None) if np.ndim(y) else float(np.interp(np.log(y), np.log(_Y), _F))
MNU = [0.0]
OMC_CMB = (0.1200, 0.0012)

def rho_nu(a, S):
    """sum over 3 species of omega_nu(a) * a^4 (i.e. in units of omega, radiation scaling removed)."""
    m = abs(S) / 3; y = np.maximum(m * a / TNU, 1e-4)
    F = np.interp(np.log(y), np.log(_Y), _F)
    if S >= 0: return 3 * OMG_NU1 * F
    return 3 * OMG_NU1 * (2 - F)

def E(z, h, omb, omc, model, p):
    a = 1.0 / (1.0 + z); S = MNU[0]
    om_m = (omb + omc) / h**2
    rg = V.OMG_GAMMA / h**2
    rnu = rho_nu(a, S) / h**2
    rnu0 = rho_nu(1.0, S) / h**2
    om_de = 1 - om_m - rg - rnu0
    return np.sqrt(om_m * a**-3 + (rg + rnu) * a**-4 + om_de * V.f_de(a, model, p))
V.E = E

def chi2(t, model, sn):
    import sn_uyumu as S_
    c = S_.chi2_tot(t, model, sn, 4 / 3)
    return c + ((t[2] - OMC_CMB[0]) / OMC_CMB[1])**2

STARTS_LOG = [[0.67, 0.0222, 0.119, 0.30, 0.5, 0.45], [0.672, 0.0223, 0.119, 0.12, 1.5, 1.26],
              [0.675, 0.0223, 0.120, 0.10, 3.87, 2.6], [0.67, 0.0223, 0.119, 0.6, 0.8, 0.5]]
def point(args):
    """Bir Σ değerinde çok başlangıçlı profil / multi-start profile at one Σ."""
    model, ds, S = args
    import sn_uyumu as S_
    MNU[0] = S
    sn = S_.SN(0.01) if ds == 'pp' else S_.DES(0.0)
    st = [[0.68, 0.0222, 0.119]] if model == 'lcdm' else STARTS_LOG
    best = None
    for s0 in st:
        r = minimize(lambda t: chi2(t, model, sn) if (model == 'lcdm' or t[3] >= 0) else 1e10, s0, method='Nelder-Mead',
                     options=dict(xatol=1e-7, fatol=1e-6, maxiter=3500, maxfev=3500))
        if best is None or r.fun < best.fun: best = r
    print(model, ds, S, round(best.fun, 3), np.round(best.x, 4), flush=True)
    return model, ds, S, float(best.fun), [float(v) for v in best.x]

if __name__ == '__main__':
    from multiprocessing import Pool
    MNU[0] = 0.06; print('check E(0)=%.6f' % E(0.0, 0.67, 0.0222, 0.12, 'lcdm', ()), 'omega_nu today', rho_nu(1.0, 0.06), 'expected', 0.06 / 93.14)
    grid = [-0.6, -0.45, -0.3, -0.2, -0.1, 0.0, 0.06, 0.12, 0.2, 0.3]
    jobs = [(m, ds, S) for ds in ('pp', 'des') for m in ('log', 'lcdm') for S in grid]
    with Pool(2) as P: R = P.map(point, jobs, chunksize=1)
    json.dump(R, open(os.path.join(HERE, 'profil.json'), 'w'), indent=0)
    for r in R: print(r[0], r[1], '%+.2f' % r[2], '%.3f' % r[3], np.round(r[4], 4))
