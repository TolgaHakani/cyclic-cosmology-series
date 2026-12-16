# Paper 65: tables for one absorption with a mobile brane phase and the three matchings of olay65.py
# (omega = 30, release at a_p = 2.87, alpha_0 = pi/2; variants A and B).
# 1. Linear regime (eta = 2e-5): k_D = (J-1)/eta at Delta_0 = 0 and k_T = (T-1)/eta at Delta_0 = pi/2.
# 2. Sixteen phases Delta_0 = k pi/8 at eta = 0.002 and 0.0185: ranges of T, f_NL, J, drift, F_iso; phases passing both
#    curvature tests; kinetic shares of nu and of the axion in the total energy density at the absorption.
# 3. Phase by phase, variant A, eta = 0.0185.
import numpy as np, sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from multiprocessing import Pool
import olay65 as o
out = []
def p_(s=""):
    print(s); out.append(s); sys.stdout.flush()
RS = (None, 3.0, 1.0, 0.3, 0.1, 0.03); AP, OM = 2.87, 30.0
rl = lambda r: "fixed" if r is None else "%g" % r
def point(args):
    var, eta, r, k = args; d = np.pi*k/8
    t = o.tests(d, eta, AP, OM, var, r, hmax=(2e-3 if k else 1e-3/max(1.0, abs(o.event(0.0, eta, AP, OM, var, r)["Uc"]))))
    e = t["e"]; return args, (t["T"], t["f"], t["J"], t["drift"], t["Fiso"], np.array([e["share_nu"], e["share_al"], e["Dc"], e["Uc"]]))
if __name__ == "__main__":
    pool = Pool(os.cpu_count())
    jobs = [(v, e, r, k) for v in "AB" for e in (2e-5, 0.002, 0.0185) for r in RS for k in range(16)]
    R = dict(pool.map(point, jobs, chunksize=4)); MS = lambda r: (0,) if r is None else (0, 1, 2)
    p_("One absorption, mobile brane phase, omega = 30, a_p = 2.87, alpha_0 = pi/2. Matchings M0, M1, M2 as in olay65.py.")
    p_()
    p_("1. Linear regime, eta = 2e-5: k_D = (J-1)/eta at Delta_0 = 0, k_T = (T-1)/eta at Delta_0 = pi/2")
    p_("   var  r       kappa       | k_D: M0        M1         M2       | k_T: M0        M1         M2")
    for v in "AB":
        for r in RS:
            a = R[(v, 2e-5, r, 0)]; b = R[(v, 2e-5, r, 4)]; ms = MS(r)
            p_("   %s    %-6s  %.3e   | " % (v, rl(r), o.kappa(2e-5, r)) + "  ".join("%9.4f" % ((a[2][m]-1)/2e-5) for m in ms) + ("" if len(ms) == 3 else " "*22) + "  | " + "  ".join("%9.4f" % ((b[0][m]-1)/2e-5) for m in ms))
    p_()
    p_("2. Sixteen phases: ranges; pass = phases with |T-1| < 0.1 and -11.1 < f_NL < 9.3; shares = largest kinetic share of nu and of the axion at the absorption")
    p_("   var  eta      r       kappa    match | T min..max          f_NL min..max        J min..max              drift min..max      F_iso min..max        pass   share nu   share axion")
    for v in "AB":
        for e in (0.002, 0.0185):
            for r in RS:
                for m in MS(r):
                    X = [R[(v, e, r, k)] for k in range(16)]; T = np.array([x[0][m] for x in X]); f = np.array([x[1][m] for x in X]); J = np.array([x[2][m] for x in X])
                    d = np.array([x[3][m] for x in X]); Fi = np.array([x[4][m] for x in X]); ok = (abs(T-1) < 0.1) & (f > o.LO) & (f < o.HI)
                    p_("   %s    %-7g  %-6s %8.3f   M%d   | %.5f..%-8.5f  %+10.4g..%-+10.4g  %10.4g..%-10.4g  %+8.4f..%-+8.4f  %9.4g..%-9.4g  %2d/16  %.2e   %.2e" % (v, e, rl(r), o.kappa(e, r), m, T.min(), T.max(), f.min(), f.max(), J.min(), J.max(), d.min(), d.max(), Fi.min(), Fi.max(), ok.sum(), max(x[5][0] for x in X), max(x[5][1] for x in X)))
    p_()
    p_("3. Phase by phase, variant A, eta = 0.0185 (Delta_c mod 2 pi in units of pi; T, f_NL, J for M0 | M1 | M2)")
    for r in RS[2:]:
        p_("   r = %s   (1/(1+r^2) = %.5f)" % (rl(r), 1/(1+r*r)))
        for k in range(16):
            x = R[("A", 0.0185, r, k)]
            p_("     Delta_0/pi = %.3f  Delta_c/pi = %+.4f  share nu = %.2e | T %.5f %.5f %.5f | f_NL %+9.4g %+9.4g %+9.4g | J %10.5g %10.5g %10.5g | F_iso %8.4g %8.4g %8.4g" % (k/8, ((x[5][2]+np.pi) % (2*np.pi) - np.pi)/np.pi, x[5][0], *x[0], *x[1], *x[2], *x[4]))
    import pickle; pickle.dump(R, open(__file__.replace(".py", "_tarama.pkl"), "wb"))
    open(__file__.replace(".py", "_cikti.txt"), "w").write("\n".join(out) + "\n")
