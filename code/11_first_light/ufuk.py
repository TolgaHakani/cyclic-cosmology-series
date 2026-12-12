"""Henüz görünmeyen galaksiler: ilk-ışık kırmızıya kayması ve gelecekteki görünürlük kabuğu.
Not-yet-visible galaxies: first-light redshift and the future visibility shell.
Arka plan / background: Paper 2 ghost-free log-periodic dark energy (eps=0 -> LCDM)."""
import sys, numpy as np
sys.path.insert(0, __import__('os').path.dirname(__file__) or '.')
import veri_uyumu as V
from scipy.integrate import cumulative_trapezoid

GLY = 2997.92458 * 3.26156e-3          # (c/100 km/s/Mpc) in Gly; divide by h

def background(theta, xmin=-25.0):
    """theta = (h, omb, omc, eps, om, ph). Returns x=ln a, eta(x) [Gly], t(x) [Gyr], eta_inf [Gly]."""
    h, omb, omc, eps, om, ph = theta
    Om = (omb + omc) / h**2; Or = V.OMG_R / h**2; Od = 1 - Om - Or
    k = 1 - 0.75 * eps
    if k <= 0: raise ValueError('eps >= 4/3: no event horizon')
    x1 = np.linspace(xmin, 5, 300001)[:-1]; x2 = np.linspace(5, 80, 300001)
    xa = np.concatenate([x1, x2]); a = np.exp(xa)
    f = V.f_de(a, 'log', (eps, om, ph)) if eps > 0 else np.ones_like(a)
    E = np.sqrt(Or * a**-4 + Om * a**-3 + Od * f)
    d = GLY / h; tH = 977.8 / (100 * h)
    eta = d * (np.exp(xmin) / np.sqrt(Or) + cumulative_trapezoid(1 / (a * E), xa, initial=0))
    t = tH * (np.exp(2 * xmin) / (2 * np.sqrt(Or)) + cumulative_trapezoid(1 / E, xa, initial=0))
    # far tail (x > 80): matter and radiation negligible; P = periodic factor of f, overflow-free
    def P(xx):
        return np.exp(3 * eps / (4 * om) * (np.sin(2 * om * xx + 2 * ph) - np.sin(2 * ph))) if eps > 0 else np.ones_like(xx)
    x3 = np.linspace(80, 80 + 60 / k, 400001)
    g = np.exp(-k * x3) / np.sqrt(Od * P(x3))
    eta3 = eta[-1] + d * cumulative_trapezoid(g, x3, initial=0)
    with np.errstate(over='ignore'):
        t3 = t[-1] + tH * cumulative_trapezoid(np.exp(0.75 * eps * x3) / np.sqrt(Od * P(x3)), x3, initial=0)
    x = np.concatenate([xa, x3[1:]]); eta = np.concatenate([eta, eta3[1:]]); t = np.concatenate([t, t3[1:]])
    tail = d * np.exp(-k * x3[-1]) / (k * np.sqrt(Od))   # < 1e-26 relative, kept for form
    return x, eta, t, eta[-1] + tail

def horizons(theta, zf=20.0):
    x, eta, t, einf = background(theta)
    e0 = np.interp(0.0, x, eta); ef = np.interp(-np.log1p(zf), x, eta)
    chi_vis, chi_max = e0 - ef, einf - ef
    return dict(PH=e0, EH=einf - e0, chi_vis=chi_vis, chi_max=chi_max,
                R=(chi_max**3 - chi_vis**3) / chi_vis**3, t0=np.interp(0.0, x, t))

def first_light(theta, chis, zf=20.0):
    """z_first and cosmic age at first light for galaxies at comoving distance chis [Gly]."""
    x, eta, t, einf = background(theta)
    xf = -np.log1p(zf); ef = np.interp(xf, x, eta)
    target = ef + np.asarray(chis, float)
    ok = target < eta[-1]
    xo = np.where(ok, np.interp(target, eta, x), np.nan)
    return np.exp(xo - xf) - 1, np.interp(xo, x, t)

LCDM = (0.6736, 0.02237, 0.1200, 0.0, 1.0, 0.0)
if __name__ == '__main__':
    print('LCDM', horizons(LCDM))
