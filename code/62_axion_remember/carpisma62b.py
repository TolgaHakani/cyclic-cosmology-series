# Paper 62 (draft), second script: (1) full circle of the relative phase and brackets for eta; (2) finite-amplitude response
# near the unstable phase with a dynamical brane phase; (3) variant C, a nucleation rate that depends on the phase.
# Uses the model of carpisma62.py. zeta_final = N(alpha) + L(alpha)/4:  T = 1 + L_a/(4N'),  f = [f0 + 5 L_aa/(24 N'^2)]/T^2.
import numpy as np, sys, itertools
from multiprocessing import Pool
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
import os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import carpisma62 as c
out = []
def p_(s=""):
    print(s); out.append(s); sys.stdout.flush()
N1 = c.N1; NP = -N1; LO, HI = c.LO, c.HI; F0S = (-7.4, -2.7, 2.6)
LA_MAX = 0.1*4*N1                      # |T-1| < 0.1
def TF(La, Laa, f0, sgn=1):            # sgn = -1: reflected phase (L_a odd, L_aa even)
    T = 1 + sgn*La/(4*NP); return T, (f0 + 5*Laa/(24*NP**2))/T**2
def der2(args):
    """five-point derivatives and a three-point estimate with step 2h as a check of the step"""
    var, kind, om, a_p, rule, eta, db, r = args
    alpha0 = np.pi/2; nu0 = alpha0 - db
    X, t_rel, dal, a_c, Eax = c.run(alpha0, nu0, eta, a_p, om, kind, "rho", var, r, full=True)
    t_p = t_rel if rule == "t" else None
    h = 2e-3; Ls = [c.run(alpha0 + k*h, nu0, eta, a_p, om, kind, rule, var, r, t_p) for k in (-2, -1, 0, 1, 2)]
    La = (Ls[0] - 8*Ls[1] + 8*Ls[3] - Ls[4])/(12*h); Laa = (-Ls[0] + 16*Ls[1] - 30*Ls[2] + 16*Ls[3] - Ls[4])/(12*h*h)
    Laa3 = (Ls[0] - 2*Ls[2] + Ls[4])/(4*h*h); La3 = (Ls[4] - Ls[0])/(4*h)
    return args, X, a_c, Eax, La, Laa, abs(Laa - Laa3), abs(La - La3), La3, Laa3
DB9 = tuple(np.pi*k/8 for k in range(9))
ETAS = (0.001, 0.0015, 0.002, 0.003, 0.005, 0.007, 0.01, 0.015, 0.02, 0.03, 0.05, 0.1)
def finite(args):
    """response over the assumed distribution of the phase (Gaussian, sigma^2 = P_dalpha, i.e. one e-fold of scales):
    D = Var(L/4)/Var(zeta0) measures the size of the added term, rho = Corr(zeta_final, zeta0) the loss of correlation."""
    var, om, eta, db, r, npts = args
    alpha0 = np.pi/2; nu0 = alpha0 - db; sig = np.sqrt(2.1e-9)/N1; f0 = -2.7
    X, t_rel, dal, a_c, Eax = c.run(alpha0, nu0, eta, 2.87, om, "lin", "rho", var, r, full=True)
    ds = sig*np.linspace(-5, 5, npts)
    L = np.array([c.run(alpha0 + d, nu0, eta, 2.87, om, "lin", "t", var, r, t_rel) for d in ds])
    w = np.exp(-0.5*(ds/sig)**2); w /= w.sum()
    z0 = NP*ds + 0.5*(6*f0/5)*NP**2*ds**2; zf = z0 + 0.25*L
    av = lambda x: (w*x).sum()
    v0 = av(z0*z0) - av(z0)**2; vL = av(L*L/16) - av(L/4)**2; vf = av(zf*zf) - av(zf)**2
    cov = av(zf*z0) - av(zf)*av(z0)
    return args, X, vL/v0, cov/np.sqrt(vf*v0), np.sqrt(vf/v0), np.ptp(L)
if __name__ == "__main__":
    pool = Pool(2)
    # ---------------------------------------------------------------- 1
    p_("1. Full circle of the relative phase db = alpha0 - nu0 (16 distinct phases by reflection: L even, L_a odd, L_aa even), fixed brane phase")
    p_("   shapes lin, exp; om = 30, 1; release a_p = 0.78, 2.87; rules rho, t; f0 = -7.4, -2.7, +2.6; |T-1| < 0.1 is a chosen tolerance (0.81 < P/P0 < 1.21)")
    grid = list(itertools.product("AB", ("lin", "exp"), (30.0, 1.0), (0.78, 2.87), ("rho", "t"), ETAS, DB9, (None,)))
    res = pool.map(der2, grid, chunksize=8)
    dmax = (0.0, None); dmaxT = 0.0; npass = 0
    for r in res:
        h = 2e-3
        for sg in (1, -1):
            T5, f5 = TF(r[4], r[5], -2.7, sg); T3, f3_ = TF(r[8], r[9], -2.7, sg)
            if abs(T5-1) < 0.1 and LO < f5 < HI:
                npass += 1; dmaxT = max(dmaxT, abs(T5-T3))
                if abs(f5-f3_) > dmax[0]: dmax = (abs(f5-f3_), r[0])
    p_("   %d derivative sets. Step check inside the passing region (|T-1| < 0.1 and Planck, f0 = -2.7; %d signed histories):" % (len(res), npass))
    p_("   largest difference of the complete f_NL between the five-point (h) and three-point (2h) estimates: %.1e; of T: %.1e" % (dmax[0], dmaxT))
    np.savez(__file__.replace(".py", "_tarama.npz"), var=np.array([r[0][0] for r in res]), kind=np.array([r[0][1] for r in res]), om=np.array([r[0][2] for r in res]),
             a_p=np.array([r[0][3] for r in res]), rule=np.array([r[0][4] for r in res]), eta=np.array([r[0][5] for r in res]), db=np.array([r[0][6] for r in res]),
             X=np.array([r[1] for r in res]), La=np.array([r[4] for r in res]), Laa=np.array([r[5] for r in res]))
    p_("   check of the reflection: T(-db) = 2 - T(db); variant B, lin, om 1, a_p 2.87, rule t, eta 0.01, db = pi/4:")
    for r in res:
        a = r[0]
        if a[:6] == ("B", "lin", 1.0, 2.87, "t", 0.01) and abs(a[6]-np.pi/4) < 1e-9:
            for sg in (1, -1): p_("     db = %+.3f: X = %.2f, absorbed at a_c = %.2f, L_a = %+.6f, L_aa = %+.6f, T = %.5f, f_NL = %+.3f (f0 = -2.7)" % ((sg*a[6], r[1], r[2], sg*r[4], r[5]) + TF(r[4], r[5], -2.7, sg)))
    p_()
    p_("   eta      " + "  ".join("%-7g" % e for e in ETAS))
    table = {}
    for var in "AB":
        rows = {"T": [], "P-7.4": [], "P-2.7": [], "P+2.6": []}
        for eta in ETAS:
            S = [r for r in res if r[0][0] == var and r[0][5] == eta]
            rows["T"].append(all(abs(r[4]) < LA_MAX for r in S))
            for f0 in F0S:
                ok = True
                for r in S:
                    for sg in (1, -1):
                        T, f = TF(r[4], r[5], f0, sg)
                        if not (T > 0 and LO < f < HI): ok = False
                rows["P%+.1f" % f0].append(ok)
        table[var] = rows
        for k, lab in (("T", "|T-1| < 0.1          "), ("P-7.4", "Planck, f0 = -7.4    "), ("P-2.7", "Planck, f0 = -2.7    "), ("P+2.6", "Planck, f0 = +2.6    ")):
            p_("   %s %s " % (var, lab) + "  ".join("%-7s" % ("pass" if x else "FAIL") for x in rows[k]))
    p_("   (pass: every sampled history and both signs of the phase)")
    p_()
    p_("   Ranges at selected couplings, f0 = -2.7, both signs of the phase:")
    for var, eta in (("A", 0.005), ("B", 0.002), ("A", 0.02), ("B", 0.01)):
        S = [r for r in res if r[0][0] == var and r[0][5] == eta]; V = np.array([TF(r[4], r[5], -2.7, sg) for r in S for sg in (1, -1)])
        p_("   variant %s, eta = %.3f: T in [%.4f, %.4f], f_NL in [%+.2f, %+.2f]" % (var, eta, V[:, 0].min(), V[:, 0].max(), V[:, 1].min(), V[:, 1].max()))
    p_()
    p_("   Root-solved boundaries on the single worst sampled history (an upper bound on the largest allowed eta, not a supremum over models):")
    for var in "AB":
        for crit in ("T", "P-2.7"):
            row = table[var][crit]
            if all(row): p_("   variant %s, %s: no failure up to eta = %g" % (var, crit, ETAS[-1])); continue
            k = row.index(False); eta_f = ETAS[k]
            S = [r for r in res if r[0][0] == var and r[0][5] == eta_f]
            if crit == "T":
                rw = max(S, key=lambda r: abs(r[4])); g = lambda e: abs(der2(rw[0][:5] + (e,) + rw[0][6:])[4]) - LA_MAX; sg = 0
            else:
                def marg(r, sg):
                    T, f = TF(r[4], r[5], -2.7, sg); return min(f - LO, HI - f) if T > 0 else -1e9
                rw, sg = min(((r, s) for r in S for s in (1, -1)), key=lambda x: marg(*x))
                def g(e, rw=rw, sg=sg):
                    r = der2(rw[0][:5] + (e,) + rw[0][6:]); return -marg(r, sg)
            lo_e = ETAS[k-1] if k > 0 else 1e-4
            try: root = brentq(g, lo_e, eta_f, xtol=1e-6)
            except ValueError: root = float("nan")
            a = rw[0]
            p_("   variant %s, %-6s: last passing sample %g, first failing %g; on the history (%s, om %g, a_p %g, %s, db = %+.3f) the boundary is eta = %.5f" % (var, crit, lo_e, eta_f, a[1], a[2], a[3], a[4], (sg if sg else 1)*a[6], root))
    p_()
    p_("   Model-independent targets (n1 = %.4f): |L_a| < %.4f for |T-1| < 0.1;  at T = 1 and f0 = -2.7: %.4f < L_aa < %.4f" % (N1, LA_MAX, (LO+2.7)*24*NP**2/5, (HI+2.7)*24*NP**2/5))
    p_()
    # ---------------------------------------------------------------- 2
    p_("2. Response over the assumed phase distribution near the unstable phase (sigma_alpha = %.2e, one e-fold of scales); lin, a_p = 2.87, rule t, f0 = -2.7" % (np.sqrt(2.1e-9)/N1))
    p_("   D = Var(L/4)/Var(zeta0);  rho = Corr(zeta_final, zeta0);  amp = [Var(zeta_final)/Var(zeta0)]^(1/2);  201 points over +-5 sigma (trapezoid with Gaussian weight)")
    p_("   var   om   eta     db      r        X          D          rho       amp     range L")
    g2 = list(itertools.product("AB", (30.0, 1.0), (0.0185, 0.1), (0.0, 0.05, np.pi/2), (None, 0.3, 0.1), (201,)))
    r2 = pool.map(finite, g2, chunksize=2)
    for a, X, D, rho, amp, rng in r2:
        p_("   %s   %5.1f  %.4f  %.3f  %-5s %9.2f  %10.3e  %+8.5f  %9.3f  %8.1e" % (a[0], a[1], a[2], a[3], "fixed" if a[4] is None else "%.1f" % a[4], X, D, rho, amp, rng))
    p_("   convergence with the sampling (A, om 30, eta 0.1, db 0, r 0.1):")
    for a, X, D, rho, amp, rng in pool.map(finite, [("A", 30.0, 0.1, 0.0, 0.1, n) for n in (100, 101, 200, 201, 400, 401)]):
        p_("     %3d points: D = %.4e, rho = %+.5f, amp = %.3f" % (a[5], D, rho, amp))
    p_()
    # ---------------------------------------------------------------- 3
    p_("3. Variant C: the nucleation rate depends on the phase (constant-rate percolation of Paper 61, vacuum-like reservoir, H^2 = a^-4 + 1)")
    p_("   I = (4 pi/3) Gamma J3(a_p) = 1 fixes the conversion; X = 1 + a_p^4; s1 = dL/dlnGamma, s2 = d2L/dlnGamma2")
    p_("   L_a = s1 g1, L_aa = s2 g1^2 + s1 g2 with g1 = d lnGamma/d alpha, g2 = d2 lnGamma/d alpha2")
    def mom(a, J): 
        q = np.sqrt(1 + a**4); return [a**4/q, J[0]/q, 2*J[1]/q, 3*J[2]/q]
    sol = solve_ivp(mom, [1e-6, 6.0], [0, 0, 0, 0], method="DOP853", rtol=1e-12, atol=1e-18, dense_output=True)
    def lnG(a): return -np.log(4*np.pi/3*sol.sol(a)[3])
    def Lof(a): return np.log(1 + a**4)
    def s12(a):
        J = sol.sol(a); q = np.sqrt(1 + a**4)
        dlnG = -3*J[2]/(J[3]*q); dL = 4*a**3/(1 + a**4); s1 = dL/dlnG
        e = 1e-4; f = lambda x: (4*x**3/(1 + x**4))/(-3*sol.sol(x)[2]/(sol.sol(x)[3]*np.sqrt(1 + x**4)))
        s2 = (f(a*(1+e)) - f(a*(1-e)))/(2*a*e)/dlnG
        BI = 3*a*J[2]/(J[3]*q)          # d ln I/dN at fixed Gamma
        return s1, s2, BI
    p_("   X        a_p     B_I=dlnI/dN   s1        s2        analytic s1 = -4(X-1)/(X B_I)   |g1| for |T-1|<0.1   g2 range at T=1, f0=-2.7 (g1=0)")
    for X in (1.36272, 1.98762, 3.30674, 10.0, 69.159, 1000.0):
        a = (X - 1)**0.25; s1, s2, BI = s12(a)
        # numerical check of s1 by finite difference in ln Gamma
        e = 1e-4; s1n = (Lof(a*(1+e)) - Lof(a*(1-e)))/(lnG(a*(1+e)) - lnG(a*(1-e)))
        lo2, hi2 = sorted(((LO+2.7)*24*NP**2/5/s1, (HI+2.7)*24*NP**2/5/s1))
        dBI = (s12(a*(1+1e-4))[2] - s12(a*(1-1e-4))[2])/(2e-4*BI); R = (X-1)/X       # d ln B_I/dN
        s2c = 4*R/BI**2*(4*(1-R) - dBI)
        p_("   %-8g %.4f  %8.4f     %+.4f  %+.4f   %+.4f (fd %+.4f)          %.4f              %+.3f .. %+.3f   s2 closed form %+.4f%s" % (X, a, BI, s1, s2, -4*(X-1)/(X*BI), s1n, LA_MAX/abs(s1), lo2, hi2, s2c, "   [B_I < 3: outside the rapid-transition regime of Paper 61, illustrative]" if BI < 3 else ""))
    p_("   g1 is the local logarithmic derivative of the rate per radian. For Gamma ~ exp[-B(1 + eta_B cos db)]: g1 = B eta_B sin(db), g2 = B eta_B cos(db); at the extrema g1 = 0 and g2 decides.")
    open(__file__.replace(".py", "_cikti.txt"), "w").write("\n".join(out) + "\n")
