# Next step after Paper 62: what a phase-dependent absorption does to the axion itself.
# Model of Paper 62 (carpisma62.py), continued past the absorption: afterwards the potential is gone, the axion is massless again,
# its velocity decays as a^-3 and the field settles at alpha_f. With radiation X a^-4 and kinetic energy K a^-6 the remaining drift is
#   d alpha = sqrt(3) alphadot_c a_c^3 K^(-1/2) asinh[ K^(1/2) / (X^(1/2) a_c) ]      (-> alphadot_c/H_c for K -> 0).
# J = d alpha_f / d alpha_0 rescales the surviving phase perturbation; T = 1 + L_a/(4N') rescales the curvature (Paper 62).
# Test 3 of Paper 52 (correlated isocurvature if the axion later is a share R_a of the dark matter): R_a < 1.9e-3 x |T/J| x g(alpha_0)/g(alpha_f),
# G(alpha) = sin alpha/(1 - cos alpha) = cot(alpha/2) (misalignment with a cosine energy whose minimum is at alpha = 0, as in Paper 52), so with alpha_0 = pi/2
# F_iso = |T/J| |tan(alpha_f/2)| multiplies the bound on R_a; the sign of J G_f/T gives the sign of the correlation.
import numpy as np, sys, os, itertools
from multiprocessing import Pool
from scipy.integrate import solve_ivp
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import carpisma62 as c
out = []
def p_(s=""):
    print(s); out.append(s); sys.stdout.flush()
F2 = c.F2; N1 = c.N1; NP = -N1
def run(alpha0, nu0, eta, a_p, om, rule, var, r, t_p=None):
    mu = 1.0/om**2; dyn = r is not None; G2 = (r*r*F2) if dyn else 1.0
    def rhs(t, u, held):
        lna, y, yd, al, ald, nu, nud = u; a = np.exp(lna); cs = np.cos(al-nu); s = np.sin(al-nu)
        v, dv = (1.0, 0.0) if held else (y, 1.0)
        if var == "A": V = (1+eta*cs)*v; Vy = (1+eta*cs)*dv; Va = -eta*s*v
        else:          w = 4*y*(1-y); V = v + eta*w*cs; Vy = dv + eta*4*(1-2*y)*cs; Va = -eta*w*s
        rho = a**-4 + 0.5*mu*yd*yd + 0.5*F2*ald*ald + (0.5*G2*nud*nud if dyn else 0.0) + V
        H = np.sqrt(rho/3)
        return [H, 0.0 if held else yd, 0.0 if held else -3*H*yd - Vy/mu, ald, -3*H*ald - Va/F2, nud if dyn else 0.0, (-3*H*nud + Va/G2) if dyn else 0.0]
    a_i = 0.02; u0 = [np.log(a_i), 1.0, 0.0, alpha0, 0.0, nu0, 0.0]; t0 = a_i**2*np.sqrt(3)/2
    kw = dict(method="DOP853", rtol=1e-11, atol=1e-13)
    if rule == "rho":
        ev = lambda t, u: u[0] - np.log(a_p); ev.terminal = True
        s1 = solve_ivp(lambda t, u: rhs(t, u, True), [t0, 1e4], u0, events=ev, **kw)
    else:
        s1 = solve_ivp(lambda t, u: rhs(t, u, True), [t0, t_p], u0, **kw)
    ev2 = lambda t, u: u[1]; ev2.terminal = True; ev2.direction = -1
    s2 = solve_ivp(lambda t, u: rhs(t, u, False), [s1.t[-1], s1.t[-1]+1e4], s1.y[:, -1], events=ev2, **kw)
    if not (s1.success and s2.success and len(s2.t_events[0]) == 1): raise RuntimeError("no absorption")
    lna, y, yd, al, ald, nu, nud = s2.y[:, -1]; a = np.exp(lna); X = 1 + 0.5*mu*yd*yd*a**4
    K = (0.5*F2*ald*ald + (0.5*G2*nud*nud if dyn else 0.0))*a**6
    tail = np.sqrt(3)*a**3*(np.arcsinh(np.sqrt(K)/(np.sqrt(X)*a))/np.sqrt(K) if K > 1e-30 else 1/(np.sqrt(X)*a))
    q = K*a**-2/X
    return np.log(X), al + ald*tail, s1.t[-1], al, q/(1+q), s1.y[3, -1]
def point(args):
    var, om, a_p, rule, eta, db, r = args
    alpha0 = np.pi/2; nu0 = alpha0 - db
    L0, af0, t_rel, ac0, omk, arel = run(alpha0, nu0, eta, a_p, om, "rho", var, r)
    t_p = t_rel if rule == "t" else None
    h = 2e-3; R = [run(alpha0 + k*h, nu0, eta, a_p, om, rule, var, r, t_p) for k in (-2, -1, 0, 1, 2)]
    d = lambda i: (R[0][i] - 8*R[1][i] + 8*R[3][i] - R[4][i])/(12*h)
    d2 = (-R[0][0] + 16*R[1][0] - 30*R[2][0] + 16*R[3][0] - R[4][0])/(12*h*h)
    return args, np.exp(L0), d(0), d(1), af0 - alpha0, ac0 - alpha0, arel - alpha0, omk, (R[3][1] - R[1][1])/(2*h), d2
def Jmin(eta, var):
    return point((var, 1.0, 2.87, "rho", eta, np.pi, None))[3]
ETAS = (0.001, 0.002, 0.005, 0.01, 0.0185, 0.05, 0.1); DBS = tuple(np.pi*k/8 for k in range(16)); LO, HI, F0 = -11.1, 9.3, -2.7
def obs(r):
    T = 1 + r[2]/(4*NP); f = (F0 + 5*r[9]/(24*NP**2))/T**2; J = r[3]; af = np.pi/2 + r[4]
    return T, f, J, abs(T/J*np.tan(af/2)), -np.sign(J*T/np.tan(af/2))        # last: sign of S/zeta = sign of G_f J/(N' T) with N' < 0
if __name__ == "__main__":
    from scipy.optimize import brentq
    pool = Pool(2)
    grid = list(itertools.product("AB", (30.0, 1.0), (0.78, 2.87), ("rho", "t"), ETAS, DBS, (None,)))
    res = pool.map(point, grid, chunksize=8)
    p_("Axion after one absorption. J = d alpha_f/d alpha_0, T = 1 + L_a/(4N'), N' = -%.4f; fixed brane phase; 16 relative phases; linear shape; alpha_0 = pi/2" % N1)
    p_("step check: largest |J(5-point) - J(3-point)| = %.1e" % max(abs(r[3]-r[8]) for r in res))
    p_()
    p_("1. Linear regime: alpha_f - alpha_0 = kD eta sin(db), J - 1 = kJ eta cos(db) (kJ = kD at first order), T - 1 = kT eta sin(db); from eta = 0.001, db = 0 and pi/2")
    p_("   var travel release rule    X        kJ        kD        kT      kD/kT    -drift/L_a   share of drift before release / before absorption")
    for var, om, a_p, rule in itertools.product("AB", (30.0, 1.0), (0.78, 2.87), ("rho", "t")):
        S = {round(r[0][5]/(np.pi/8)): r for r in res if r[0][:5] == (var, om, a_p, rule, 0.001)}
        kJ = (S[0][3]-1)/0.001; kD = S[4][4]/0.001; kT = (S[4][2]/(4*NP))/0.001
        p_("   %s   %-5s  %-5g   %-4s  %8.4g  %8.2f  %8.2f  %8.2f  %7.2f    %8.3f     %.2f / %.2f" % (var, "fast" if om == 30 else "slow", a_p, rule, S[4][1], kJ, kD, kT, kD/kT, -S[4][4]/S[4][2], S[4][6]/S[4][4], S[4][5]/S[4][4]))
    p_()
    p_("2. Ranges over the 16 phases: J, T, |T/J|, F_iso = |T/J| |tan(alpha_f/2)| (factor on the bound R_a < 1.9e-3 of Paper 52), drift, kinetic share of the total energy after the absorption")
    p_("   var travel release rule  eta      J min..max           T min..max          |T/J| min..max      F_iso min..max       max|drift| (rad)  max kin. share")
    for var, om, a_p, rule, eta in itertools.product("AB", (30.0, 1.0), (0.78, 2.87), ("rho", "t"), ETAS):
        S = [r for r in res if r[0][:5] == (var, om, a_p, rule, eta)]; O = np.array([obs(r) for r in S]); q = np.abs(O[:, 0]/O[:, 2])
        p_("   %s   %-5s  %-5g   %-4s  %-7g  %8.3f..%-9.3f  %7.3f..%-8.3f  %8.3f..%-9.3f  %8.3f..%-9.3f  %9.3e       %.2e" % (var, "fast" if om == 30 else "slow", a_p, rule, eta, O[:, 2].min(), O[:, 2].max(), O[:, 0].min(), O[:, 0].max(), q.min(), q.max(), O[:, 3].min(), O[:, 3].max(), max(abs(r[4]) for r in S), max(r[7] for r in S)))
    p_()
    p_("3. All histories together: ranges of |T/J| and F_iso; then only the histories that pass both curvature tests of Paper 62 (|T-1| < 0.1 and %.1f < f_NL < %.1f, f0 = %.1f)" % (LO, HI, F0))
    p_("   eta       |T/J| all            F_iso all            var   passing   F_iso of the passing histories   R_a bound (x 1.9e-3)    J of the passing")
    for eta in ETAS:
        S = [r for r in res if r[0][4] == eta]; O = np.array([obs(r) for r in S]); q = np.abs(O[:, 0]/O[:, 2])
        for var in "AB":
            P = np.array([obs(r) for r in S if r[0][0] == var]); ok = (abs(P[:, 0]-1) < 0.1) & (P[:, 1] > LO) & (P[:, 1] < HI); n = int(ok.sum())
            p_("   %-7g  %7.3f..%-9.3f  %7.3f..%-9.3f    %s    %3d/%-3d   %s" % (eta, q.min(), q.max(), O[:, 3].min(), O[:, 3].max(), var, n, len(P), ("%7.3f..%-8.3f          %.2e..%.2e    %.3f..%.3f" % (P[ok, 3].min(), P[ok, 3].max(), 1.9e-3*P[ok, 3].min(), 1.9e-3*P[ok, 3].max(), P[ok, 2].min(), P[ok, 2].max())) if n else "-"))
    p_()
    p_("4. Two histories that pass both curvature tests (variant A, slow travel, release at a = 2.87, fixed radiation density, eta = 0.0185)")
    for r in res:
        if r[0][:5] == ("A", 1.0, 2.87, "rho", 0.0185) and round(r[0][5]/(np.pi/8)) in (14, 6):
            T, f, J, F, sg = obs(r); p_("   db = %+.4f: T = %.4f, f_NL = %+.2f, J = %.4f, drift = %+.4f, F_iso = %.4f, R_a < %.2e, sign of S/zeta: %+d" % (r[0][5] if r[0][5] < np.pi else r[0][5]-2*np.pi, T, f, J, r[4], F, 1.9e-3*F, sg))
    p_()
    p_("5. Zero of J at the stable minimum (db = pi), slow linear travel, release at a = 2.87, fixed radiation density")
    for var in "AB": p_("   variant %s: J = 0 at eta = %.6f" % (var, brentq(Jmin, 0.02, 0.05, args=(var,), xtol=1e-9)))
    p_()
    p_("6. Variant B, fast limit: -drift/L_a -> 3/(13 f_alpha^2) = 54/13 = %.5f  (impulse 8 tau/(15 H f^2); arrival time 16 H tau/3 and friction 8 H tau/5 in d ln(Q a^4)/dp; 3 H^2 R = 1)" % (54/13))
    p_("   eta = 1e-4, db = pi/2;   omega:   " + "   ".join("%-8g" % w for w in (1, 3, 10, 30, 100, 300, 1000)))
    for a_p in (0.78, 2.87):
        rr = pool.map(point, [("B", float(w), a_p, "rho", 1e-4, np.pi/2, None) for w in (1, 3, 10, 30, 100, 300, 1000)])
        p_("   release a = %-5g              " % a_p + "   ".join("%-8.5f" % (-r[4]/r[2]) for r in rr))
    p_("   same for variant A (no such limit expected): " + "   ".join("%-8.3f" % (-r[4]/r[2]) for r in pool.map(point, [("A", float(w), 2.87, "rho", 1e-4, np.pi/2, None) for w in (1, 30, 1000)])))
    p_()
    p_("7. Largest eta of the sample for which every history keeps |J - 1| < 0.1; 0.9 < F_iso < 1.1; |T - 1| < 0.1")
    for var in "AB":
        mx = lambda test: max([e for e in ETAS if all(test(r) for r in res if r[0][0] == var and r[0][4] == e)] or [0])
        p_("   variant %s: J %g;  F_iso %g;  T %g" % (var, mx(lambda r: abs(r[3]-1) < 0.1), mx(lambda r: 0.9 < obs(r)[3] < 1.1), mx(lambda r: abs(r[2]/(4*NP)) < 0.1)))
    np.savez(__file__.replace(".py", "_tarama.npz"), key=np.array([str(r[0]) for r in res]), val=np.array([r[1:] for r in res], float))
    open(__file__.replace(".py", "_cikti.txt"), "w").write("\n".join(out) + "\n")
