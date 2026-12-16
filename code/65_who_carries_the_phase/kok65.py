# Paper 65: the window of initial relative phases that fail a curvature test of Paper 62, for one absorption with a
# mobile brane phase (variant A, omega = 30, eta = 0.0185), for the three matchings of olay65.py.
# Tests: |T - 1| < 0.1 and -11.1 < f_NL < 9.3. For each test separately the edges are found by root finding (Brent) between
# neighbouring points of a grid in delta = Delta_0 (logarithmic from 1e-6 to pi merged with a linear one); the failing
# intervals are summed, and the union over the tests is formed from the refined intervals. Both signs of delta are
# treated: L = ln X is even in delta, so T(-delta) = 2 - T(delta) and the second derivative is the same; J is even and the
# drift is odd, so F_iso(-delta) differs from F_iso(delta) and both sides enter the F_iso columns (grid estimate, alpha_0 = pi/2).
# The whole scan is repeated on a grid twice as dense; the two results are printed side by side.
import numpy as np, sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from multiprocessing import Pool
from scipy.optimize import brentq
import olay65 as o
out = []
def p_(s=""):
    print(s); out.append(s); sys.stdout.flush()
ETA, OM = 0.0185, 30.0
AP = {1: 2.87, 4: 1.157006, 7: 0.938854, 13: 0.769351}
RS = (None, 1.0, 0.3, 0.1, 0.03)
NAMES = ("T", "f_lo", "f_hi")
def grid(n):
    return np.unique(np.concatenate([np.logspace(-6, np.log10(np.pi), n), np.linspace(0, np.pi, n)[1:]]))
def merge(iv):
    iv = sorted(iv); res = []
    for a, b in iv:
        if res and a <= res[-1][1]: res[-1][1] = max(res[-1][1], b)
        else: res.append([a, b])
    return res
def job(args):
    a_p, r, n = args; cache = {}
    def ev(d):
        if d not in cache:
            t = o.tests(d, ETA, a_p, OM, "A", r); cache[d] = (t["T"], t["L2"], t["J"], t["e"]["share_nu"], t["drift"])
        return cache[d]
    def g(d, sg, m, k):
        T, L2 = ev(d)[0][m], ev(d)[1][m]; Ts = 1 + sg*(T - 1); f = (o.F0 + 5*L2/(24*o.NP**2))/Ts**2
        return (abs(Ts - 1) - 0.1, o.LO - f, f - o.HI)[k]          # positive = fails
    G = grid(n); res = {}
    for m in (0, 1, 2):
        allv = []; per = []
        for k in range(3):
            iv = []
            for sg in (1, -1):
                v = np.array([g(d, sg, m, k) for d in G]); start = 0.0 if v[0] > 0 else None
                for i in range(len(G)-1):
                    if (v[i] > 0) != (v[i+1] > 0):
                        x = brentq(lambda d: g(d, sg, m, k), G[i], G[i+1], xtol=1e-13, rtol=1e-11)
                        if start is None: start = x
                        else: iv.append((sg*start, sg*x) if sg > 0 else (sg*x, sg*start)); start = None
                if start is not None: iv.append((sg*start, sg*np.pi) if sg > 0 else (-np.pi, sg*start))
            iv = merge(iv); per.append(iv); allv += iv
        un = merge(allv); ln = lambda I: sum(b - a for a, b in I)/(2*np.pi)
        Fs = lambda sg: np.array([abs((1 + sg*(ev(d)[0][m] - 1))/ev(d)[2][m]*np.tan((o.A0 + sg*ev(d)[4][m])/2)) for d in G])   # J even, drift odd in delta
        Fp, Fm = Fs(1), Fs(-1); Fi = np.concatenate([Fp, Fm]); fF = lambda F: np.trapezoid((abs(F - 1) > 0.1).astype(float), G)
        res[m] = dict(frac=[ln(I) for I in per], union=ln(un), nint=len(un), edge=max([max(abs(a), abs(b)) for a, b in un]) if un else 0.0,
                      iv=un, fracF=(fF(Fp) + fF(Fm))/(2*np.pi), Fmin=Fi.min(), Fmax=Fi.max(), Tmax=max(abs(ev(d)[0][m] - 1) for d in G))
    res["share"] = max(ev(d)[3] for d in G); res["neval"] = len(cache)
    return args, res
rl = lambda r: "fixed" if r is None else "%g" % r
if __name__ == "__main__":
    pool = Pool(os.cpu_count()); jobs = [(AP[n], r, N) for N in (150, 300) for n in AP for r in RS]
    R = dict(pool.map(job, jobs, chunksize=1))
    p_("Window of failing phases, variant A, eta = 0.0185, omega = 30. Shares of the circle of Delta_0, from root finding.")
    p_("Columns: share failing |T-1| < 0.1, f_NL > -11.1, f_NL < 9.3, their union (number of disjoint intervals, outermost edge in rad),")
    p_("then the union on the grid twice as dense, the share with |F_iso - 1| > 0.1 (alpha_0 = pi/2), and the largest kinetic share of nu at the absorption.")
    p_("   n   a_p       r       kappa    match |  T        f_lo      f_hi     | union     (int, edge)     | union x2  | F_iso>10%  F_iso min..max        | max share nu")
    for n in AP:
        for r in RS:
            for m in (0, 1, 2):
                if r is None and m > 0: continue
                a = R[(AP[n], r, 150)]; b = R[(AP[n], r, 300)]; x = a[m]
                p_("  %2d   %.6f  %-6s %8.3f   M%d   | %.5f  %.5f  %.5f | %.5f   (%d, %.5f)   | %.5f   | %.4f     %9.4g..%-9.4g | %.2e" % (n, AP[n], rl(r), o.kappa(ETA, r), m, x["frac"][0], x["frac"][1], x["frac"][2], x["union"], x["nint"], x["edge"], b[m]["union"], b[m]["fracF"], b[m]["Fmin"], b[m]["Fmax"], a["share"]))
    p_()
    p_("Failing intervals of Delta_0 (rad), dense grid, n = 1 (a_p = 2.87)")
    for r in RS:
        for m in (0, 1, 2):
            if r is None and m > 0: continue
            p_("   r = %-6s M%d: %s" % (rl(r), m, "  ".join("[%+.6f, %+.6f]" % (a, b) for a, b in R[(2.87, r, 300)][m]["iv"]) or "none"))
    import pickle; pickle.dump(R, open(__file__.replace(".py", "_tarama.pkl"), "wb"))
    open(__file__.replace(".py", "_cikti.txt"), "w").write("\n".join(out) + "\n")
