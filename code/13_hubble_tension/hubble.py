"""Hubble gerilimi ve hayaletsiz log-periyodik karanlık enerji / Hubble tension and ghost-free log-periodic dark energy.
(1) sabit fiziksel yoğunluklarda ve sabit D_M(z*)'da H0 kayması / H0 shift at fixed physical densities and fixed D_M(z*);
(2) LCDM profil olabilirliği; (3) SH0ES önseliyle uyumlar / fits with a SH0ES prior."""
import sys, os, json, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
LIK = sys.argv[1] if len(sys.argv) > 1 else '.'
sys.path.insert(0, LIK); os.chdir(LIK)
import veri_uyumu as V
from scipy.integrate import quad
from scipy.optimize import brentq, minimize

ZS = 1089.9
SH0ES = (73.18, 0.88)        # Riess et al. 2025, ApJL 992 (HST+JWST Cepheids + TRGB)
CCHP = (70.39, 1.94)         # Freedman et al. 2025, ApJ (TRGB; stat, sys, SN in quadrature)

def DM(h, omb, omc, p):
    Om = (omb + omc) / h**2; Or = V.OMG_R / h**2; Od = 1 - Om - Or
    def iE(lnzp1):
        z = np.expm1(lnzp1); a = 1 / (1 + z)
        f = V.f_de(np.array(a), 'log', p) if p[0] > 0 else 1.0
        return (1 + z) / np.sqrt(Or * (1 + z)**4 + Om * (1 + z)**3 + Od * f)
    return quad(iE, 0, np.log1p(ZS), limit=400)[0] / h     # in units of c/(100 km/s/Mpc)

def h_shift(eps, om, ph, base):
    h0, omb, omc = base; target = DM(h0, omb, omc, (0.0, 1.0, 0.0))
    return brentq(lambda h: DM(h, omb, omc, (eps, om, ph)) - target, 0.5, 0.8, xtol=1e-9)

if __name__ == '__main__':
    import sn_uyumu as S
    out = {}
    L = np.load(os.path.join(HERE, 'lcdm_fit.npy'), allow_pickle=True).item()
    base = tuple(L['pp'][0])
    # (1) scan
    rows = []
    for eps in (0.05, 0.1, 0.2, 0.4, 0.6):
        for om in (1.0, 2.0, 3.87, 8.0):
            for ph in np.linspace(0, np.pi, 7)[:-1]:
                rows.append([eps, om, ph, 100 * (h_shift(eps, om, ph, base) - base[0])])
    rows = np.array(rows); np.save(os.path.join(HERE, 'scan_h.npy'), rows)
    out['scan'] = {f'{e}': [float(rows[rows[:, 0] == e, 3].min()), float(rows[rows[:, 0] == e, 3].mean()), float(rows[rows[:, 0] == e, 3].max())]
                   for e in (0.05, 0.1, 0.2, 0.4, 0.6)}
    print('scan dH0 (min, mean, max):', out['scan'])
    # (2) LCDM profile in h (Pantheon+)
    sn = S.SN(0.01); prof = []
    for h in np.arange(0.670, 0.6961, 0.002):
        r = minimize(lambda t: S.chi2_tot([h, t[0], t[1]], 'lcdm', sn), [0.0221, 0.117], method='Nelder-Mead',
                     options=dict(xatol=1e-7, fatol=1e-6))
        prof.append([100 * h, r.fun])
    prof = np.array(prof); np.save(os.path.join(HERE, 'prof_lcdm.npy'), prof)
    c = np.polyfit(prof[:, 0], prof[:, 1], 2); hb = -c[1] / (2 * c[0]); sg = 1 / np.sqrt(c[0])
    out['lcdm_H0'] = [float(hb), float(sg)]; print('LCDM H0 = %.2f +- %.2f' % (hb, sg))
    # (3) fits with SH0ES prior
    res = {}
    for lab, sn_ in [('pp', sn), ('des', S.DES(0.0))]:
        for prior in (None, SH0ES):
            pen = (lambda t: 0.0) if prior is None else (lambda t: ((100 * t[0] - prior[0]) / prior[1])**2)
            r0 = minimize(lambda t: S.chi2_tot(t, 'lcdm', sn_) + pen(t), [0.69, 0.0222, 0.117], method='Nelder-Mead',
                          options=dict(xatol=1e-7, fatol=1e-6, maxiter=4000))
            best = None
            for st in ([0.67, 0.0222, 0.115, 0.1, 3.87, 2.54], [0.67, 0.0222, 0.115, 0.1, 2.2, 1.5],
                       [0.68, 0.0222, 0.117, 0.03, 1.0, 0.5], [0.69, 0.0222, 0.117, 0.01, 6.0, 1.0]):
                r = minimize(lambda t: S.chi2_tot(t, 'log', sn_, 4 / 3) + pen(t) if t[3] >= 0 else 1e10, st,
                             method='Nelder-Mead', options=dict(xatol=1e-7, fatol=1e-6, maxiter=8000, maxfev=12000))
                if best is None or r.fun < best.fun: best = r
            key = f"{lab}_{'shoes' if prior else 'none'}"
            res[key] = dict(lcdm=[float(r0.fun), 100 * float(r0.x[0])], log=[float(best.fun), 100 * float(best.x[0]), float(best.x[3])])
            print(key, res[key])
    out['fits'] = res
    json.dump(out, open(os.path.join(HERE, 'hubble.json'), 'w'), indent=1)
