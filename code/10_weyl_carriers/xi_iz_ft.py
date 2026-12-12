"""Konformal bağlaşım xi'nin log-periyodik ize etkisi / effect of the non-minimal coupling xi on the log-periodic imprint.
Mode eq. (x = ln a): s'' + (3-eps_H) s' + [(k/aH)^2 + 6 xi (2-eps_H)] s = 0, Paper 4 background, Bunch-Davies."""
import sys, numpy as np
sys.path.insert(0, __import__('os').path.dirname(__file__) or '.')
from modlar import lnH, epsH
from scipy.integrate import solve_ivp
from multiprocessing import Pool

def one(args):
    L, eps, om, ph, xi, Kin, XF = args
    xi_ = L - np.log(Kin); xe = XF
    for _ in range(30): xi_ = L - np.log(Kin) - lnH(xi_, eps, om, ph)
    k = np.exp(L); aHi = np.exp(xi_ + lnH(xi_, eps, om, ph))
    s0 = 1 / (np.exp(xi_) * np.sqrt(2 * k)) + 0j; ds0 = s0 * (-1j * k / aHi - 1)
    def rhs(x, y):
        s = y[0] + 1j * y[1]; ds = y[2] + 1j * y[3]
        eh = epsH(x, eps, om, ph); q = k / np.exp(x + lnH(x, eps, om, ph))
        dds = -(3 - eh) * ds - (q * q + 6 * xi * (2 - eh)) * s
        return [ds.real, ds.imag, dds.real, dds.imag]
    sol = solve_ivp(rhs, (xi_, xe), [s0.real, s0.imag, ds0.real, ds0.imag], method='DOP853', rtol=1e-9, atol=1e-16 * abs(s0))
    s = sol.y[0, -1] + 1j * sol.y[1, -1]
    return 3 * L + 2 * np.log(abs(s))

def fit(lnk, lnP, wlog):
    best = None
    for w in np.linspace(0.95 * wlog, 1.05 * wlog, 301):
        X = np.c_[np.ones_like(lnk), lnk, np.cos(w * lnk), np.sin(w * lnk)]
        c, *_ = np.linalg.lstsq(X, lnP, rcond=None); r = np.sum((X @ c - lnP)**2)
        if best is None or r < best[0]: best = (r, w, c)
    r, w, c = best
    return w, c[1], np.hypot(c[2], c[3]), np.sqrt(r / len(lnk))

if __name__ == '__main__':
    eps, om, ph = float(sys.argv[1]), float(sys.argv[2]), 0.7
    lnk = np.linspace(-3, 3, 181); wlog = 2 * om / (1 - 0.75 * eps)
    XIS = [0.0, 0.02, 0.05, 0.08, 0.11, 0.14, 0.16, 1/6]
    rows = []
    with Pool(2) as P:
        for xi in XIS:
            XF = lnk.max() - np.log(1e-3) + 1.0
            lnP = np.array(P.map(one, [(L, eps, om, ph, xi, 300.0, XF) for L in lnk]))
            w, tilt, A, rms = fit(lnk, lnP, wlog); rows.append((xi, tilt, A, w, rms))
            print('xi=%.4f tilt=%.4f A=%.3e wlog=%.3f rms=%.1e' % rows[-1], flush=True)
    R = np.array(rows); np.save('xi_iz_ft_%s_%s.npy' % (eps, om), R)
    print('A/A0:', np.round(R[:, 2] / R[0, 2], 4))
