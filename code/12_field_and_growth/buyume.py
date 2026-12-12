"""Yapı büyümesi: D(a), f, sigma8, f*sigma8, S8 / structure growth for ghost-free log-periodic dark energy.
Kanonik skaler (c_s^2=1): karanlık enerji pertürbasyonları ses ufkunun içinde ihmal edilebilir;
madde büyümesi arka plandan belirlenir. A_s CMB'den sabit (Planck 2018)."""
import sys, os, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import veri_uyumu as V
from scipy.integrate import solve_ivp, quad

AS, NS, KP = 2.101e-9, 0.9649, 0.05          # Planck 2018 (k_pivot in 1/Mpc)
TCMB = 2.7255 / 2.7
# fσ8 (RSD-only, SDSS final consensus, Alam et al. 2021 Table III)
RSD = np.array([[0.15, 0.53, 0.16], [0.38, 0.500, 0.047], [0.51, 0.455, 0.039],
                [0.70, 0.448, 0.043], [0.85, 0.315, 0.095], [1.48, 0.462, 0.045]])
S8_KIDS = (0.815, 0.016, 0.021)              # KiDS-Legacy cosmic shear (Wright et al. 2025): +0.016 / -0.021

def bg(theta):
    h, omb, omc = theta[:3]
    eps, om, ph = (theta[3:6] if len(theta) > 3 else (0.0, 1.0, 0.0))
    Om = (omb + omc) / h**2; Or = V.OMG_R / h**2; Od = 1 - Om - Or
    def E2(x):
        a = np.exp(x); f = V.f_de(a, 'log', (eps, om, ph)) if eps > 0 else 1.0
        return Or / a**4 + Om / a**3 + Od * f
    def dlnE(x, d=1e-5): return (np.log(E2(x + d)) - np.log(E2(x - d))) / (4 * d)
    return Om, E2, dlnE

def growth(theta, zs=None):
    """D normalised to a deep in matter era (D/a -> 1 at a=1e-3 up to radiation); returns D(1), f(z), D(z)."""
    Om, E2, dlnE = bg(theta)
    def rhs(x, y):
        d, dp = y; Omx = Om * np.exp(-3 * x) / E2(x)
        return [dp, -(2 + dlnE(x)) * dp + 1.5 * Omx * d]
    x0 = np.log(1e-3)
    s = solve_ivp(rhs, (x0, 0.0), [1e-3, 1e-3], rtol=1e-8, atol=1e-12, dense_output=True)
    D1 = s.y[0, -1]
    out = {'D1': D1}
    if zs is not None:
        xs = -np.log1p(np.asarray(zs)); Y = s.sol(xs)
        out['f'] = Y[1] / Y[0]; out['D'] = Y[0] / D1
    return out

def T_nw(k, h, omb, omc):   # EH98 no-wiggle transfer; k in h/Mpc
    wm = omb + omc; Om = wm / h**2; fb = omb / wm
    s = 44.5 * np.log(9.83 / wm) / np.sqrt(1 + 10 * omb**0.75)
    aG = 1 - 0.328 * np.log(431 * wm) * fb + 0.38 * np.log(22.3 * wm) * fb**2
    G = Om * h * (aG + (1 - aG) / (1 + (0.43 * k * h * s)**4))
    q = k * TCMB**2 / G
    L0 = np.log(2 * np.e + 1.8 * q); C0 = 14.2 + 731 / (1 + 62.5 * q)
    return L0 / (L0 + C0 * q * q)

def sigma8_raw(theta, D1):
    h, omb, omc = theta[:3]; Om = (omb + omc) / h**2
    W = lambda y: 3 * (np.sin(y) - y * np.cos(y)) / y**3
    def integ(lk):
        k = np.exp(lk)                                   # h/Mpc
        kH = k * 2997.92458                              # k / H0 (dimensionless)
        Pz = (4 / 25) * AS * (k * h / KP)**(NS - 1) * kH**4 * T_nw(k, h, omb, omc)**2 * D1**2 / Om**2
        return Pz * W(8 * k)**2                          # Delta^2(k) W^2
    return np.sqrt(quad(integ, np.log(1e-4), np.log(60), limit=400)[0])

PLANCK = (0.6736, 0.02237, 0.1200)
_CAL = 0.8111 / sigma8_raw(PLANCK, growth(PLANCK)['D1'])   # removes the few-% EH98 / initial-condition offset

def predict(theta, zs=RSD[:, 0]):
    g = growth(theta, zs); s8 = _CAL * sigma8_raw(theta, g['D1'])
    h, omb, omc = theta[:3]; Om = (omb + omc) / h**2
    return dict(s8=s8, S8=s8 * np.sqrt(Om / 0.3), fs8=g['f'] * g['D'] * s8, Om=Om, H0=100 * h)

def chi2_growth(p):
    c_rsd = np.sum(((p['fs8'] - RSD[:, 1]) / RSD[:, 2])**2)
    m, up, lo = S8_KIDS; sig = up if p['S8'] > m else lo
    return c_rsd, ((p['S8'] - m) / sig)**2

if __name__ == '__main__':
    print('cal', _CAL)
    for lab, th in [('Planck LCDM', PLANCK), ('log eps=0.115', (0.6705, 0.02229, 0.1151, 0.115, 3.87, 2.544)),
                    ('log eps=0.6', (0.6705, 0.02229, 0.1151, 0.6, 1.0, 0.7))]:
        p = predict(th); print(lab, 's8=%.4f S8=%.4f' % (p['s8'], p['S8']), np.round(p['fs8'], 4), chi2_growth(p))
