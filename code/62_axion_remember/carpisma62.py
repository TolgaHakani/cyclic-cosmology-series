# Paper 62 (draft): response of one rekindling to the surviving phase of the S-axion.
# Toy four-dimensional model of one absorption (M_Pl = 1, V0 = 1, radiation rho_r = a^-4, equality at a = 1).
#   y: position of the bulk brane, y = 1 at the mirror (held until release), y = 0 at our brane (absorption)
#   alpha = a*theta: phase of the S-axion, f_alpha^2 = 1/(2 A_s^2)   (Z = 1/(2 s^2), A_s = a*s)
#   nu: phase of the axion of the bulk brane (optional), f_nu = r * f_alpha
#   variant A ("endpoint"): V = [1 + eta cos(alpha - nu)] v(y)      the liberated energy itself depends on the phase
#   variant B ("path"):     V = v(y) + eta 4y(1-y) cos(alpha - nu)   only the force on the way depends on the phase
#   kinetic term (mu/2) ydot^2, mu = 1/om^2;  Q = (mu/2) ydot^2 at y = 0;  X = 1 + Q/rho_r(t_c);  L = ln X
#   zeta = N' d_alpha + N'' d_alpha^2/2  =>  L' = L_a/N',  L'' = L_aa/N'^2 - (6 f0/5) L_a/N';  T = 1 + L'/4, f = f0/T + 5L''/(24T^2)
import numpy as np, sys, itertools
from multiprocessing import Pool
from scipy.integrate import solve_ivp
out = []
def p_(s=""):
    print(s); out.append(s); sys.stdout.flush()
AS = 3.0; F2 = 1/(2*AS**2); N1 = 0.0615; LO, HI = -11.1, 9.3
def vshape(y, kind):
    if kind == "lin": return y, 1.0
    c = 4.0; e = np.exp(c*y); return (e-1)/(np.exp(c)-1), c*e/(np.exp(c)-1)
def run(alpha0, nu0, eta, a_p, om, kind, rule, var, r, t_p=None, full=False):
    mu = 1.0/om**2; dyn = r is not None; G2 = (r*r*F2) if dyn else 1.0
    def rhs(t, u, held):
        lna, y, yd, al, ald, nu, nud = u; a = np.exp(lna); c = np.cos(al-nu); s = np.sin(al-nu)
        v, dv = (1.0, 0.0) if held else vshape(y, kind)
        if var == "A": V = (1+eta*c)*v; Vy = (1+eta*c)*dv; Va = -eta*s*v
        else:          w = 4*y*(1-y); V = v + eta*w*c; Vy = dv + eta*4*(1-2*y)*c; Va = -eta*w*s
        rho = a**-4 + 0.5*mu*yd*yd + 0.5*F2*ald*ald + (0.5*G2*nud*nud if dyn else 0.0) + V
        H = np.sqrt(max(rho, 1e-300)/3)
        return [H, 0.0 if held else yd, 0.0 if held else -3*H*yd - Vy/mu, ald, -3*H*ald - Va/F2,
                nud if dyn else 0.0, (-3*H*nud + Va/G2) if dyn else 0.0]
    a_i = 0.02; u0 = [np.log(a_i), 1.0, 0.0, alpha0, 0.0, nu0, 0.0]; t0 = a_i**2*np.sqrt(3)/2
    kw = dict(method="DOP853", rtol=1e-11, atol=1e-13)
    if rule == "rho":
        ev = lambda t, u: u[0] - np.log(a_p); ev.terminal = True
        s1 = solve_ivp(lambda t, u: rhs(t, u, True), [t0, 1e4], u0, events=ev, **kw)
    else:
        s1 = solve_ivp(lambda t, u: rhs(t, u, True), [t0, t_p], u0, **kw)
    u1 = s1.y[:, -1].copy(); t1 = s1.t[-1]
    ev2 = lambda t, u: u[1]; ev2.terminal = True; ev2.direction = -1
    s2 = solve_ivp(lambda t, u: rhs(t, u, False), [t1, t1+1e4], u1, events=ev2, **kw)
    if not (s1.success and s2.success and len(s2.t_events[0]) == 1): raise RuntimeError("integration did not end at the absorption")
    lna, y, yd = s2.y[0, -1], s2.y[1, -1], s2.y[2, -1]; a = np.exp(lna)
    X = 1 + 0.5*mu*yd*yd*a**4
    if full: return X, t1, s2.y[3, -1]-alpha0, a, (0.5*F2*s2.y[4, -1]**2 + (0.5*G2*s2.y[6, -1]**2 if dyn else 0.0))*a**4
    return np.log(X)
def derivs(args):
    var, kind, om, a_p, rule, eta, db, r = args
    alpha0 = np.pi/2; nu0 = alpha0 - db
    X, t_rel, dal, a_c, Eax = run(alpha0, nu0, eta, a_p, om, kind, "rho", var, r, full=True)
    t_p = t_rel if rule == "t" else None
    h = 2e-3; Ls = [run(alpha0 + k*h, nu0, eta, a_p, om, kind, rule, var, r, t_p) for k in (-2, -1, 0, 1, 2)]
    La = (Ls[0] - 8*Ls[1] + 8*Ls[3] - Ls[4])/(12*h); Laa = (-Ls[0] + 16*Ls[1] - 30*Ls[2] + 16*Ls[3] - Ls[4])/(12*h*h)
    return args, X, dal, La, Laa
def stats(La, Laa, f0):
    Np = -N1; L1 = La/Np; L2 = Laa/Np**2 - (6*f0/5)*La/Np; T = 1 + L1/4
    return L1, L2, T, f0/T + 5*L2/(24*T*T)
DBS = (0.0, np.pi/4, np.pi/2, 3*np.pi/4, np.pi)
if __name__ == "__main__":
    pool = Pool(2)
    p_("0. Fast, frozen limit of variant A (analytic): L = ln[1 + a_p^4 (1 + eta cos db)],  L_a = -(X-1)/X * eta sin(db)/A;")
    p_("   |L'| <= 16.3 eta, T - 1 -> 4.07 eta; axion mass from the same term: m^2/H^2 = 6 A_s^2 eta (X-1)/X at the conversion (= 1 for eta = %.4f)" % (1/(6*AS**2)))
    p_("   db = alpha0 - nu0: db = 0 is the maximum of the axion potential (unstable), db = pi its minimum.")
    p_()
    p_("1. Fixed brane phase nu; A_s = %.0f, n1 = %.4f, alpha0 = pi/2, f0 = -2.7" % (AS, N1))
    p_("   var shape   om   a_p  rule   eta     db      X      d_alpha    L_a        L_aa        L'       L''       T      f_NL")
    grid = list(itertools.product("AB", ("lin", "exp"), (30.0, 1.0), (0.78, 2.87), ("rho", "t"), (0.003, 0.0185, 0.1), DBS, (None,)))
    res1 = pool.map(derivs, grid, chunksize=4)
    for a, X, dal, La, Laa in res1:
        L1, L2, T, f = stats(La, Laa, -2.7)
        p_("   %s   %-4s %5.1f  %.2f  %-4s  %.4f  %.3f  %8.2f  %+8.1e  %+.3e  %+.3e  %+7.3f %+9.2f %7.3f %+8.2f" % (a[0], a[1], a[2], a[3], a[4], a[5], a[6], X, dal, La, Laa, L1, L2, T, f))
    p_()
    p_("2. Summary of 1 (Planck 2 sigma %.1f < f_NL < %.1f; f0 = -2.7)" % (LO, HI))
    for var in "AB":
        for eta in (0.003, 0.0185, 0.1):
            S = np.array([stats(La, Laa, -2.7) for a, X, dal, La, Laa in res1 if a[0] == var and a[5] == eta])
            p_("   variant %s, eta = %.4f: T in [%.3f, %.3f], f_NL in [%+.2f, %+.2f], max|L'| = %.3f, max|L''| = %.2f, inside Planck %d of %d" % (var, eta, S[:, 2].min(), S[:, 2].max(), S[:, 3].min(), S[:, 3].max(), abs(S[:, 0]).max(), abs(S[:, 1]).max(), ((S[:, 3] > LO) & (S[:, 3] < HI)).sum(), len(S)))
    p_()
    p_("3. Largest eta that keeps every run inside Planck and |T-1| < 0.1, for f0 = -7.4, -2.7, +2.6 (shape lin; om 30, 1; a_p 0.78, 2.87; both rules; five db)")
    etas = (0.001, 0.002, 0.005, 0.01, 0.02, 0.03, 0.05, 0.1, 0.2)
    grid3 = list(itertools.product("AB", ("lin",), (30.0, 1.0), (0.78, 2.87), ("rho", "t"), etas, DBS, (None,)))
    res3 = pool.map(derivs, grid3, chunksize=4)
    for var in "AB":
        for dbset, lab in ((DBS, "all phases"), (DBS[2:], "db >= pi/2 (stable side)")):
            for f0 in (-7.4, -2.7, 2.6):
                line = []
                for eta in etas:
                    S = np.array([stats(La, Laa, f0) for a, X, dal, La, Laa in res3 if a[0] == var and a[5] == eta and a[6] in dbset])
                    okP = ((S[:, 3] > LO) & (S[:, 3] < HI) & (S[:, 2] > 0)).all(); okT = (abs(S[:, 2]-1) < 0.1).all()
                    line.append("%s%s" % ("P" if okP else "-", "T" if okT else "-"))
                p_("   variant %s, %-24s f0 = %+4.1f: " % (var, lab, f0) + "  ".join("%g:%s" % (e, l) for e, l in zip(etas, line)))
    p_("   (P: all inside Planck; T: all |T-1| < 0.1)")
    p_()
    p_("4. Dynamical brane phase nu with f_nu = r f_alpha (shape lin, a_p = 2.87, rule t, f0 = -2.7)")
    p_("   var    om   eta     db      r      X       L_a        L_aa        T      f_NL")
    grid4 = list(itertools.product("AB", ("lin",), (30.0, 1.0), (2.87,), ("t",), (0.0185, 0.1), (np.pi/4, np.pi/2), (None, 1.0, 0.3, 0.1)))
    res4 = pool.map(derivs, grid4, chunksize=2)
    for a, X, dal, La, Laa in res4:
        L1, L2, T, f = stats(La, Laa, -2.7)
        p_("   %s   %5.1f  %.4f  %.3f  %-5s %8.2f  %+.3e  %+.3e  %7.3f %+8.2f" % (a[0], a[2], a[5], a[6], "fixed" if a[7] is None else "%.1f" % a[7], X, La, Laa, T, f))
    open(__file__.replace(".py", "_cikti.txt"), "w").write("\n".join(out) + "\n")
