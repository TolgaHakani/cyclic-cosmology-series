"""epsilon taraması ve asimptotik ilk-ışık formülünün sınanması / eps scan and test of the asymptotic first-light law."""
import numpy as np, json
from ufuk import background, horizons, first_light, LCDM, GLY
import veri_uyumu as V
TH = (0.6705, 0.02229, 0.1151, 0.115, 3.87, 2.544)    # Pantheon+ chain start / representative point
def withe(eps, om=None, ph=None):
    t = list(TH); t[3] = eps
    if om is not None: t[4] = om
    if ph is not None: t[5] = ph
    return tuple(t)
def asym(theta, zf=20.0):
    """first-order asymptotic z_first(dchi) vs numerics."""
    h, omb, omc, eps, om, ph = theta
    Od = 1 - (omb + omc) / h**2 - V.OMG_R / h**2; k = 1 - 0.75 * eps
    A = GLY / h / np.sqrt(Od) * np.exp(3 * eps * np.sin(2 * ph) / (8 * om))
    x, eta, t, einf = background(theta)
    xf = -np.log1p(zf); ef = np.interp(xf, x, eta); cmax = einf - ef
    dchi = np.logspace(-6, 0, 400) * cmax * 0.2
    zn, _ = first_light(theta, cmax - dchi, zf)
    lna0 = np.log(A / (k * dchi)) / k
    # one fixed-point step for delta(x) at the leading-order x
    Th = 2 * om * lna0 + 2 * ph
    dl = 3 * eps * k / (8 * om) * (k * np.sin(Th) + 2 * om * np.cos(Th)) / (k**2 + 4 * om**2)
    za0 = np.exp(lna0 - xf) - 1
    za1 = np.exp(lna0 + np.log1p(-dl) / k - xf) - 1
    return dchi, zn, za0, za1
if __name__ == '__main__':
    res = {}
    eps = np.r_[0, 0.05, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 2/3, 0.8, 0.9, 1.0, 1.1, 1.2, 1.25, 1.3]
    sc = np.array([[e, *[horizons(withe(e))[k] for k in ('EH', 'chi_vis', 'chi_max', 'R')]] for e in eps])
    np.save('scan.npy', sc)
    for r in sc: print('eps=%.3f EH=%.2f vis=%.2f max=%.2f R=%.2f' % tuple(r))
    for lab, th in [('model', TH), ('eps0.6_om1', withe(0.6, 1.0, 0.7)), ('eps1.0_om1', withe(1.0, 1.0, 0.7))]:
        d, zn, z0, z1 = asym(th)
        m = np.isfinite(zn) & (d < 0.02 * d.max() * 5)
        e0 = np.max(np.abs((1+z0[m])/(1+zn[m]) - 1)); e1 = np.max(np.abs((1+z1[m])/(1+zn[m]) - 1))
        print(lab, 'max rel err leading %.2e, first-order %.2e' % (e0, e1))
        res[lab] = [e0, e1]; np.save(f'asym_{lab}.npy', np.c_[d, zn, z0, z1])
    json.dump(res, open('asym.json', 'w'))
