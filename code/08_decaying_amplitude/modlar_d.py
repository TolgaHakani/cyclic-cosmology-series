"""Makale 4 mod denklemi, sönümlü genlikle / Paper 4 mode equation with decaying amplitude.
eps(x) = eps_s exp(-gamma x) (x=0: pivot modes exit), lnH = -(3/2) F(x)."""
import numpy as np, sys
from scipy.integrate import solve_ivp
from multiprocessing import Pool
from sonum import F

def lnH(x, es, om, ph, g): return -1.5 * F(x, es, om, ph, g)
def epsH(x, es, om, ph, g): return 1.5 * es * np.exp(-g * x) * np.sin(om * x + ph)**2

def one(args):
    L, es, om, ph, g, Kin, Kend = args
    xi = L - np.log(Kin); xe = L - np.log(Kend)
    from scipy.optimize import brentq
    xi = brentq(lambda x: L - x - lnH(x, es, om, ph, g) - np.log(Kin), L - np.log(Kin) - 3, L - np.log(Kin) + 3)
    xe = brentq(lambda x: L - x - lnH(x, es, om, ph, g) - np.log(Kend), L - np.log(Kend) - 3, L - np.log(Kend) + 3)
    k = np.exp(L); aHi = np.exp(xi + lnH(xi, es, om, ph, g))
    s0 = 1 / (np.exp(xi) * np.sqrt(2 * k)) + 0j; ds0 = s0 * (-1j * k / aHi - 1)
    def rhs(x, y):
        s = y[0] + 1j * y[1]; ds = y[2] + 1j * y[3]
        q = k / np.exp(x + lnH(x, es, om, ph, g))
        dds = -(3 - epsH(x, es, om, ph, g)) * ds - q * q * s
        return [ds.real, ds.imag, dds.real, dds.imag]
    sol = solve_ivp(rhs, (xi, xe), [s0.real, s0.imag, ds0.real, ds0.imag], method='DOP853', rtol=1e-9, atol=1e-15 * abs(s0))
    s = sol.y[0, -1] + 1j * sol.y[1, -1]
    return 3 * L + 2 * np.log(abs(s))

def spektrum(lnk, es, om, ph, g, Kin=300.0, Kend=1e-3):
    with Pool(2) as P:
        return np.array(P.map(one, [(L, es, om, ph, g, Kin, Kend) for L in lnk]))

def uydur(lnk, lnP, g, wlog):
    best = None
    env = np.exp(-g * lnk)
    for w in np.linspace(0.9 * wlog, 1.1 * wlog, 401):
        X = np.c_[np.ones_like(lnk), lnk, 0.5 * lnk**2, env * np.cos(w * lnk), env * np.sin(w * lnk)]
        c, *_ = np.linalg.lstsq(X, lnP, rcond=None)
        r = np.sum((X @ c - lnP)**2)
        if best is None or r < best[0]: best = (r, w, c)
    r, w, c = best
    return dict(w=w, ns1=c[1], run=c[2], A=np.hypot(c[3], c[4]), rms=np.sqrt(r / len(lnk)))

if __name__ == '__main__':
    lnk = np.linspace(-3, 3, 241)
    rows = []
    CASES = [(0.023, 3.0, 0.0), (0.023, 3.0, 0.1), (0.023, 3.0, 0.3), (0.05, 3.0, 0.1), (0.023, 6.0, 0.2)] if len(sys.argv) < 2 else [(0.023, 6.0, 0.2)]
    for es, om, g in CASES:
        P = spektrum(lnk, es, om, 0.7, g)
        e = 0.75 * es; wlog = 2 * om / (1 - e)
        fit = uydur(lnk, P, g, wlog)
        ns_th = -2 * e / (1 - e); run_th = 2 * g * e / (1 - e)**3
        rows.append((es, om, g, fit['ns1'], ns_th, fit['run'], run_th, fit['w'], wlog, fit['A'], fit['rms']))
        print('eps*=%.3f om=%.1f g=%.2f | ns-1 num %.5f th %.5f | running num %.5f th %.5f | wlog num %.3f th %.3f | A %.4f rms %.1e' % rows[-1], flush=True)
    np.save('modlar_d%s.npy' % ('' if len(sys.argv) < 2 else '_'+sys.argv[1]), np.array(rows))
