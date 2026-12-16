# Paper 67: the one-event map of matching M2 and its finite-amplitude statistics.
# Under M2 every event of a sequence starts at rest, so one event is a map of the relative phase u = alpha - nu alone:
#     alpha -> alpha + D(u),   ln X = l(u),      D odd, l even, both 2 pi periodic; u = 0 is the unstable point (variant A).
# 1. the map on a logarithmic grid in |u| (integrated with tolerances that follow a displacement of 1e-22 from the maximum),
# 2. moments of the infinitesimal response from the tangent equation:  E[j^2] = 1 + <D'^2>,  E[l'^2],  and the product laws,
# 3. finite amplitude: two histories through the same branes, initial separation h_0 ~ N(0, 2 sigma^2); after an event
#        h' = h + D(u+h) - D(u),   u uniform.   C_D(h) = <[D(u+h)-D(u)]^2>_u,  C_l(h) = <[l(u+h)-l(u)]^2>_u  (graded quadrature)
#        E[h_n^2] = E[h_0^2] + sum_k E[C_D(h_k)],   E[(Delta L_n)^2] = sum_k E[C_l(h_k)]      (exact; cross terms vanish)
#    the distribution of h_k is sampled, the conditional means C_D, C_l are quadratures.
#        V_D = E[h_n^2]/(2 sigma^2) - 1,    V_L = E[(Delta L_n)^2]/(32 N'^2 sigma^2).
import numpy as np, sys, os, pickle
from multiprocessing import Pool
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicSpline
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import dizi67 as d_
out = []
def p_(s=""):
    print(s); out.append(s); sys.stdout.flush()
ETA = 0.0185; SIG = 7.45e-4; UMIN = 1e-22; NP = d_.NP; B_ = os.path.dirname(os.path.abspath(__file__))
def one(args):
    """M2 event from rest at relative phase u (nu_0 = 0): D(u) = alpha_c - u, ln X, and their derivatives with respect
    to u from the tangent equation (complex-step Jacobian-vector product with event corrections, as in dizi67.py)."""
    u, a_p, r = args; mu = 1.0/d_.OM**2; G2 = r*r*d_.F2
    at = np.array([1e-13, 1e-13, 1e-13, 1e-32, 1e-32, 1e-32, 1e-32] + [1e-13]*7); kw = dict(method="DOP853", rtol=1e-11, atol=at)
    w0 = np.array([np.log(d_.AI), 1.0, 0.0, u, 0.0, 0.0, 0.0, 0, 0, 0, 1.0, 0, 0, 0])
    e1 = lambda t, w: w[0] - np.log(a_p); e1.terminal = True
    s1 = solve_ivp(lambda t, w: d_.aug(t, w, True, ETA, mu, "A", G2), [0, 1e4], w0, events=e1, **kw)
    w = s1.y[:, -1].copy(); f = d_.rhs(w[:7], True, ETA, mu, "A", G2); w[7:] -= f*w[7]/f[0]; w[0] = np.log(a_p)
    e2 = lambda t, w: w[1]; e2.terminal = True; e2.direction = -1
    s2 = solve_ivp(lambda t, w: d_.aug(t, w, False, ETA, mu, "A", G2), [0, 1e4], w, events=e2, **kw)
    if not (s1.success and s2.success and len(s1.t_events[0]) == 1 and len(s2.t_events[0]) == 1): raise RuntimeError("release or absorption not reached")
    w = s2.y_events[0][0].copy(); f = d_.rhs(w[:7], False, ETA, mu, "A", G2); w[7:] -= f*w[8]/f[1]; w[1] = 0.0
    q = w[:7]; v = w[7:]; sc = d_.EPS/max(1.0, np.abs(v).max()); c = d_.closing(q + 1j*sc*v, mu, r, G2, 2)
    return c[1].real - u, c[0].real, abs(c[2].real), c[1].imag/sc - 1.0, c[0].imag/sc
class Map:
    def __init__(self, a_p, r, npts, pool):
        self.x = np.linspace(np.log(UMIN), np.log(np.pi), npts); u = np.exp(self.x); u[-1] = np.pi
        R = np.array(pool.map(one, [(v, a_p, r) for v in u], chunksize=16)); R[-1, 0] = 0.0
        self.Dv, self.lv, self.vmax, self.dDv, self.dlv = R[:, 0], R[:, 1], R[:, 2].max(), R[:, 3], R[:, 4]
        self.sD = CubicSpline(self.x, self.Dv); self.sl = CubicSpline(self.x, self.lv)
    def _wrap(self, u): return np.where(np.abs(u) <= np.pi, u, (u + np.pi) % (2*np.pi) - np.pi)      # no rounding near u = 0
    def D(self, u):
        u = self._wrap(np.asarray(u, float)); a = np.abs(u); x = np.log(np.maximum(a, UMIN))
        return np.sign(u)*np.where(a < UMIN, self.Dv[0]*a/UMIN, self.sD(x))
    def l(self, u):
        u = self._wrap(np.asarray(u, float)); return self.sl(np.log(np.maximum(np.abs(u), UMIN)))
    def dD(self, u):          # dD/du, u > 0
        return self.sD(np.log(u), 1)/u
    def dl(self, u):
        return self.sl(np.log(u), 1)/u
GX, GW = np.polynomial.legendre.leggauss(8)
def panels(breaks, per_decade=12):
    """Mesh on [-pi, pi] graded geometrically towards every point of `breaks`."""
    g = np.exp(np.linspace(np.log(UMIN), np.log(2*np.pi), int(per_decade*np.log10(2*np.pi/UMIN)) + 1))
    pts = [np.array([-np.pi, np.pi])]
    for b in breaks: pts += [b + g, b - g, np.array([b])]
    p = np.unique(np.concatenate(pts)); return p[(p >= -np.pi) & (p <= np.pi)]
def quad(f, p):
    a, b = p[:-1], p[1:]; u = 0.5*(a + b)[:, None] + 0.5*(b - a)[:, None]*GX[None, :]
    return np.sum(0.5*(b - a)[:, None]*GW[None, :]*f(u))
def moments(m):
    """<D'>, <D'^2>, <l'^2> over the circle from the tangent values on the grid: int f du = int f u dx (Simpson in x = ln u);
    the last value repeats <D'^2> with every second grid point (counted from u = pi, so that the end point is kept).
    The part |u| < 1e-22 is left out (for r = 0.03 and one event about 1e-4 of <D'^2>)."""
    from scipy.integrate import simpson
    u = np.exp(m.x); I = lambda f: simpson(f*u, x=m.x)/np.pi; Ih = lambda f: simpson((f*u)[::-2][::-1], x=m.x[::-2][::-1])/np.pi
    return 1 + I(m.dDv), 1 + I(m.dDv**2), I(m.dlv**2), 1 + Ih(m.dDv**2)
def Ctab(m, hs):
    CD, Cl = [], []
    for h in hs:
        p = panels([0.0, -h])
        CD.append(quad(lambda u: (m.D(u + h) - m.D(u))**2, p)/(2*np.pi)); Cl.append(quad(lambda u: (m.l(u + h) - m.l(u))**2, p)/(2*np.pi))
    return np.array(CD), np.array(Cl)
def finite(m, n, hs, CD, Cl, nsamp=4_000_000, seed=67):
    rng = np.random.default_rng(seed); h = rng.normal(0, np.sqrt(2)*SIG, nsamp); lh = np.log(hs)
    c = lambda C, h: np.exp(np.interp(np.log(np.clip(np.abs(h), hs[0], hs[-1])), lh, np.log(C)))*np.where(np.abs(h) < hs[0], (np.abs(h)/hs[0])**2, 1.0)
    SD = Sl = 0.0; clip = 0; s2 = (h*h).mean()/2            # the sample's own variance replaces sigma^2 (removes its sampling error)
    for k in range(n):
        SD += c(CD, h).mean(); Sl += c(Cl, h).mean(); clip = max(clip, int((np.abs(h) > hs[-1]).sum()))
        u = rng.uniform(-np.pi, np.pi, nsamp); h = h + m.D(u + h) - m.D(u)
    return SD/(2*s2), Sl/(32*NP**2*s2), (h*h).mean()/(2*s2) - 1, clip
if __name__ == "__main__":
    ap, _ = pickle.load(open(os.path.join(B_, "dizi67_i_tarama.pkl"), "rb")); pool = Pool(os.cpu_count())
    hs = np.exp(np.linspace(np.log(1e-7), np.log(0.2), 73))
    p_("One-event map of matching M2 (variant A, eta = 0.0185, omega = 30), u = 0 the unstable point; sigma_alpha = 7.45e-4 (Paper 62)")
    p_("1. Infinitesimal response: E[j] - 1, E[j^2] - 1, E[l'^2]; n events: E[J_n^2] - 1 = E[j^2]^n - 1, rms(T-1) = sqrt(E[l'^2] sum_k E[j^2]^k)/(4|N'|)")
    p_("2. Finite amplitude: V_D, V_L from the conditional means (h_k sampled, 4e6 pairs); V_D(direct) = the same from the sampled h_n itself")
    p_("   two resolutions of the map (grid points in ln|u| between 1e-22 and pi)")
    p_("    r     n    a_p        grid   D(1e-18)       E[j]-1     E[j^2]-1      (half grid)   E[l'^2]        E[J_n^2]-1    rms(T-1)      V_D         sqrt(1+V_D)  V_L         sqrt(V_L)   V_D(direct)  |h|>0.2  max exit velocity")
    cases = [(r, n) for r in (0.03, 0.1, 0.3, 1.0) for n in d_.NS]
    for r, n in cases:
        for npts in (1200, 2400):
            m = Map(ap[n], r, npts, pool); j1, j2, l2, j2h = moments(m); CD, Cl = Ctab(m, hs)
            VD, VL, VDd, clip = finite(m, n, hs, CD, Cl)
            jn = j2**n - 1; rT = np.sqrt(l2*sum(j2**k for k in range(n)))/(4*abs(NP))
            p_("   %-5g %2d   %.6f   %4d   %.6e  %+.2e  %.6e  %.6e  %.6e   %.6e  %.6e  %.6e  %.6f     %.6e  %.6f    %.4e    %d      %.1e" % (
                r, n, ap[n], npts, float(m.D(1e-18)), j1 - 1, j2 - 1, j2h - 1, l2, jn, rT, VD, np.sqrt(1 + VD), VL, np.sqrt(VL), VDd, clip, m.vmax))
    open(__file__.replace(".py", "_cikti.txt"), "w").write("\n".join(out) + "\n")
