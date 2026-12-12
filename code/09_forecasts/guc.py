"""Doğrusal madde güç spektrumu (EH98 kıpırtısız) ve büyüme / linear P(k) (EH98 no-wiggle) and growth."""
import numpy as np
from scipy.integrate import quad
H, OMB, OMC, NS, S8 = 0.674, 0.0224, 0.120, 0.965, 0.811
OM = (OMB + OMC) / H**2; FB = OMB / (OMB + OMC); TH = 2.7255 / 2.7

def T_nw(k):  # k in h/Mpc
    wm = OM * H**2
    s = 44.5 * np.log(9.83 / wm) / np.sqrt(1 + 10 * OMB**0.75)  # Mpc
    aG = 1 - 0.328 * np.log(431 * wm) * FB + 0.38 * np.log(22.3 * wm) * FB**2
    G = OM * H * (aG + (1 - aG) / (1 + (0.43 * k * H * s)**4))
    q = k * TH**2 / G
    L0 = np.log(2 * np.e + 1.8 * q); C0 = 14.2 + 731 / (1 + 62.5 * q)
    return L0 / (L0 + C0 * q * q)

def _sig8_raw():
    W = lambda x: 3 * (np.sin(x) - x * np.cos(x)) / x**3
    f = lambda lk: (np.exp(lk)**(3 + NS) * T_nw(np.exp(lk))**2 * W(8 * np.exp(lk))**2) / (2 * np.pi**2)
    return np.sqrt(quad(f, np.log(1e-4), np.log(50), limit=400)[0])
NORM = (S8 / _sig8_raw())**2

def Pm(k, z=0.0):
    return NORM * k**NS * T_nw(k)**2 * D(z)**2

def D(z):  # LCDM growth normalized to 1 at z=0
    E = lambda a: np.sqrt(OM / a**3 + 1 - OM)
    g = lambda a: 2.5 * OM * E(a) * quad(lambda x: 1 / (x * E(x))**3, 1e-8, a)[0]
    return g(1 / (1 + z)) / g(1.0)

def f_growth(z):
    a = 1 / (1 + z); Omz = OM / a**3 / (OM / a**3 + 1 - OM)
    return Omz**0.55

if __name__ == '__main__':
    for k in (0.02, 0.1, 0.14, 0.2):
        print('k=%.2f P(z=0)=%.0f (Mpc/h)^3' % (k, Pm(k)))
    print('D(1)=%.3f' % D(1.0))
