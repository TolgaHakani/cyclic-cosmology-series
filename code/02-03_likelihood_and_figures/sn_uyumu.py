"""
Pantheon+ süpernova olabilirliği (SH0ES kalibrasyonu olmadan) ve BAO+BBN+theta_* ile birleşimi.
Pantheon+ SN likelihood (without SH0ES calibration), combined with BAO+BBN+theta_*.

Veri / Data: Brout et al. 2022, Scolnic et al. 2022 (github.com/PantheonPlusSH0ES/DataRelease)
  Pantheon+SH0ES.dat, Pantheon+SH0ES_STAT+SYS.cov
Seçim / Cut: zHD > ZMIN (varsayılan 0.01), Sefeid kalibratörleri dışarıda.
Mutlak kadir M analitik olarak marjinalleştirilir (H0'dan bağımsız şekil bilgisi).
"""
import numpy as np
import veri_uyumu as V

_d = np.genfromtxt('sn/Pantheon+SH0ES.dat', names=True, dtype=None, encoding=None)
_N0 = len(_d)
_cov_full = np.loadtxt('sn/Pantheon+SH0ES_STAT+SYS.cov', skiprows=1).reshape(_N0, _N0)


class SN:
    def __init__(self, zmin=0.01):
        m = (_d['zHD'] > zmin) & (_d['IS_CALIBRATOR'] == 0)
        self.zhd = _d['zHD'][m]; self.zhel = _d['zHEL'][m]; self.mb = _d['m_b_corr'][m]
        self.Ci = np.linalg.inv(_cov_full[np.ix_(m, m)])
        self.n = int(m.sum()); self.lz = np.log1p(self.zhd)
        self.s0 = self.Ci.sum()

    def chi2(self, dm_grid):
        dl = (1 + self.zhel) * np.interp(self.lz, V._X, dm_grid)
        r = self.mb - 5 * np.log10(dl) - 25
        Cr = self.Ci @ r
        return r @ Cr - Cr.sum() ** 2 / self.s0


def chi2_tot(theta, model, sn, eps_max=1.0):
    c = V.chi2_fast(theta, model, eps_max)
    if c >= 1e9:
        return c
    h, omb, omc = theta[:3]
    with np.errstate(all="ignore"):
        z, Ez, dm, rsg = V._grids(h, omb, omc, model, tuple(theta[3:]))
    c += sn.chi2(dm)
    return c if np.isfinite(c) else 1e10


class DES:
    """DES-SN5YR (Dovekie yeniden kalibrasyonu) / DES-SN5YR Dovekie recalibration.
    STATSYS.npz üst üçgen olarak paketlenmiş TERS kovaryans içerir (köşegen ~ 1/sigma^2 doğrulandı).
    STATSYS.npz holds the packed upper triangle of the INVERSE covariance."""
    def __init__(self, zmin=0.0):
        import pandas as pd
        m = pd.read_csv('des/HD.csv', sep=r'\s+', comment='#')  # DES-Dovekie_HD.csv (kovaryansla aynı sıra / same order as covariance)
        d = np.load('des/STATSYS.npz'); n = int(d['nsn'][0])
        M = np.zeros((n, n)); iu = np.triu_indices(n); M[iu] = d['cov']; M = M + M.T - np.diag(np.diag(M))
        sel = (m['zHD'].values > zmin)
        if sel.all():
            self.Ci = M
        else:
            C = np.linalg.inv(M); self.Ci = np.linalg.inv(C[np.ix_(sel, sel)])
        self.zhd = m['zHD'].values[sel]; self.zhel = m['zHEL'].values[sel]; self.mb = m['MU'].values[sel]
        self.n = int(sel.sum()); self.lz = np.log1p(self.zhd); self.s0 = self.Ci.sum()

    chi2 = SN.chi2
