# Paper 63, second script: the axion phase through a sequence of absorptions.
# Sequence model of Paper 62 (dizi62.py): event i in its own units, the axion state (alpha, d alpha/dt) carried over,
# the reservoir of event i+1 a fixed multiple (0.02)^4 of the radiation left by event i. After the last absorption the
# potential is gone and the asymptotic drift is added (izo63.py). J = d alpha_f/d alpha_0 along the whole trajectory,
# T = 1 + L_a/(4N'), F_iso = |T/J| |tan(alpha_f/2)| for alpha_0 = pi/2.
# Checks: (i) J before the tail against the product of the transfer matrices M_i = d(alpha, v)_out/d(alpha, v)_in;
#         (ii) the same against the product of the isolated-event Jacobians (entry velocity held fixed).
import numpy as np, sys, itertools
from multiprocessing import Pool
from scipy.integrate import solve_ivp
out = []
def p_(s=""):
    print(s); out.append(s); sys.stdout.flush()
AS = 3.0; F2 = 1/(2*AS**2); N1 = 0.0615; NP = -N1; LO, HI, F0 = -11.1, 9.3, -2.7; AI = 0.02
def event(al0, ald0, nu, eta, a_p, om, var, t_p=None):
    mu = 1.0/om**2
    def rhs(t, u, held):
        lna, y, yd, al, ald = u; a = np.exp(lna); c = np.cos(al-nu); s = np.sin(al-nu)
        if held: v, dv = 1.0, 0.0
        else:    v, dv = y, 1.0
        if var == "A": V = (1+eta*c)*v; Vy = (1+eta*c)*dv; Va = -eta*s*v
        else:          w = 4*y*(1-y); V = v + eta*w*c; Vy = dv + eta*4*(1-2*y)*c; Va = -eta*w*s
        H = np.sqrt((a**-4 + 0.5*mu*yd*yd + 0.5*F2*ald*ald + V)/3)
        return [H, 0.0 if held else yd, 0.0 if held else -3*H*yd - Vy/mu, ald, -3*H*ald - Va/F2]
    kw = dict(method="DOP853", rtol=1e-11, atol=1e-13)
    t0 = AI**2*np.sqrt(3)/2; u0 = [np.log(AI), 1.0, 0.0, al0, ald0]
    if t_p is None:
        ev = lambda t, u: u[0] - np.log(a_p); ev.terminal = True
        s1 = solve_ivp(lambda t, u: rhs(t, u, True), [t0, 1e4], u0, events=ev, **kw)
    else:
        s1 = solve_ivp(lambda t, u: rhs(t, u, True), [t0, t_p], u0, **kw)
    ev2 = lambda t, u: u[1]; ev2.terminal = True; ev2.direction = -1
    s2 = solve_ivp(lambda t, u: rhs(t, u, False), [s1.t[-1], s1.t[-1]+1e4], s1.y[:, -1], events=ev2, **kw)
    if not (s1.success and s2.success and len(s2.t_events[0]) == 1): raise RuntimeError("integration did not end at the absorption")
    lna, y, yd, al, ald = s2.y[:, -1]; a = np.exp(lna); X = 1 + 0.5*mu*yd*yd*a**4
    lam = AI**4 * X*a**-4
    K = 0.5*F2*ald*ald*a**6
    tail = ald*np.sqrt(3)*a**3*(np.arcsinh(np.sqrt(K)/(np.sqrt(X)*a))/np.sqrt(K) if K > 1e-30 else 1/(np.sqrt(X)*a))
    return np.log(X), al, ald/np.sqrt(lam), s1.t[-1], tail
def sequence(alpha0, nus, eta, a_p, om, var, tps=None, states=False):
    al, ald = alpha0, 0.0; L = 0.0; ts = []; st = [(al, ald)]
    for i, nu in enumerate(nus):
        l, al, ald, t1, tail = event(al, ald, nu, eta, a_p, om, var, None if tps is None else tps[i])
        L += l; ts.append(t1); st.append((al, ald))
    return (L, al + tail, al, ts, st) if states else (L, al + tail, al, ts)
def nus_of(n, db, seed):
    alpha0 = np.pi/2
    if seed is None: return [alpha0 - db]*n
    rng = np.random.default_rng(seed); nus = list(alpha0 - db - rng.uniform(0, 2*np.pi, n)); nus[0] = alpha0 - db; return nus
def derivs(args):
    var, n, a_p, om, rule, eta, db, seed = args
    alpha0 = np.pi/2; nus = nus_of(n, db, seed)
    L0, af, ac, ts = sequence(alpha0, nus, eta, a_p, om, var)
    tps = ts if rule == "t" else None
    h = 2e-3; R = [sequence(alpha0 + k*h, nus, eta, a_p, om, var, tps) for k in (-2, -1, 0, 1, 2)]
    d = lambda i: (R[0][i] - 8*R[1][i] + 8*R[3][i] - R[4][i])/(12*h)
    Laa = (-R[0][0] + 16*R[1][0] - 30*R[2][0] + 16*R[3][0] - R[4][0])/(12*h*h)
    return args, np.exp(L0), d(0), Laa, d(1), d(2), af - alpha0
def matrices(args):
    var, n, a_p, om, eta, db = args
    alpha0 = np.pi/2; nus = nus_of(n, db, None)
    L0, af, ac, ts, st = sequence(alpha0, nus, eta, a_p, om, var, states=True)
    M = np.eye(2); Jfro = 1.0; ha = 1e-4
    for i, nu in enumerate(nus):
        al, v = st[i]; hv = 1e-4*max(abs(v), 1e-3)
        f = lambda a_, v_: np.array(event(a_, v_, nu, eta, a_p, om, var)[1:3])
        ca = (f(al+ha, v) - f(al-ha, v))/(2*ha); cv = (f(al, v+hv) - f(al, v-hv))/(2*hv)
        M = np.array([[ca[0], cv[0]], [ca[1], cv[1]]]) @ M; Jfro *= ca[0]
    h = 2e-3; R = [sequence(alpha0 + k*h, nus, eta, a_p, om, var)[2] for k in (-2, -1, 1, 2)]
    return args, (R[0] - 8*R[1] + 8*R[2] - R[3])/(12*h), M[0, 0], Jfro
def obs(r):
    T = 1 + r[2]/(4*NP); f = (F0 + 5*r[3]/(24*NP**2))/T**2; J = r[4]; af = np.pi/2 + r[6]
    return T, f, J, abs(T/J*np.tan(af/2))
PH16 = tuple(np.pi*k/8 for k in range(16)); PH8 = PH16[::2]; ETAS = (0.002, 0.007, 0.0185)
cases = ((1, 2.87), (4, 1.23), (7, 1.0), (13, 0.78))
if __name__ == "__main__":
    pool = Pool(2)
    g1 = [(v, n, ap, 30.0, rule, e, db, None) for v in "AB" for n, ap in cases for rule in ("rho", "t") for e in ETAS for db in PH16]
    g2 = [(v, n, ap, 30.0, "rho", e, db, sd) for v in "AB" for n, ap in cases[1:] for e in ETAS for db in PH8 for sd in range(1, 9)]
    res = pool.map(derivs, g1 + g2, chunksize=4)
    p_("Axion phase through a sequence of n absorptions (fast travel, linear shape, alpha_0 = pi/2, N' = -%.4f)" % N1)
    p_()
    p_("1. Linear regime (eta = 0.002), same brane phase for all events: J - 1 = kJ eta cos(db), T - 1 = kT eta sin(db)")
    p_("   var rule   n   X_total     kJ       kT     kJ/kJ(1)   kT/kT(1)")
    base = {}
    for var in "AB":
        for rule in ("rho", "t"):
            for n, ap in cases:
                S = {round(r[0][6]/(np.pi/8)): r for r in res if r[0][:6] == (var, n, ap, 30.0, rule, 0.002) and r[0][7] is None}
                kJ = (S[0][4]-1)/0.002; kT = (S[4][2]/(4*NP))/0.002
                if n == 1: base[(var, rule)] = (kJ, kT)
                p_("   %s   %-4s  %2d   %7.1f  %8.2f  %7.2f   %7.2f   %7.2f" % (var, rule, n, S[4][1], kJ, kT, kJ/base[(var, rule)][0], kT/base[(var, rule)][1]))
    p_()
    p_("2. Ranges over the phases: J, T, F_iso; number of phases that pass both curvature tests of Paper 62 and F_iso among them")
    p_("   var rule   n  phases   eta       J min..max          T min..max        F_iso min..max        pass    F_iso of the passing")
    for var in "AB":
        for rule in ("rho", "t"):
            for n, ap in cases:
                for lab in ("same", "indep"):
                    if lab == "indep" and (n == 1 or rule == "t"): continue
                    for eta in ETAS:
                        S = [r for r in res if r[0][:6] == (var, n, ap, 30.0, rule, eta) and ((r[0][7] is None) == (lab == "same"))]
                        O = np.array([obs(r) for r in S]); ok = (abs(O[:, 0]-1) < 0.1) & (O[:, 1] > LO) & (O[:, 1] < HI)
                        p_("   %s   %-4s  %2d  %-6s  %-7g  %7.3f..%-8.3f  %7.3f..%-7.3f  %8.3f..%-9.3f  %3d/%-3d  %s" % (var, rule, n, lab, eta, O[:, 2].min(), O[:, 2].max(), O[:, 0].min(), O[:, 0].max(), O[:, 3].min(), O[:, 3].max(), ok.sum(), len(S), ("%.3f..%.3f" % (O[ok, 3].min(), O[ok, 3].max())) if ok.any() else "-"))
    p_()
    p_("3. Chain rule (variant A and B, fixed radiation density, eta = 0.0185, same phase): J at the last absorption (before the tail)")
    p_("   var   n    db      full derivative   product of transfer matrices   product of isolated Jacobians (velocity frozen)")
    mg = [(v, n, ap, 30.0, 0.0185, db) for v in "AB" for n, ap in cases for db in (0.0, np.pi/2, np.pi)]
    for a, Jf, Jm, Jp in pool.map(matrices, mg, chunksize=2):
        p_("   %s    %2d   %.3f   %12.5f      %12.5f                   %12.5f" % (a[0], a[1], a[5], Jf, Jm, Jp))
    np.savez(__file__.replace(".py", "_tarama.npz"), key=np.array([str(r[0]) for r in res]), val=np.array([r[1:] for r in res], float))
    open(__file__.replace(".py", "_cikti.txt"), "w").write("\n".join(out) + "\n")
