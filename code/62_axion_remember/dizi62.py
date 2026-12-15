# Paper 62, fourth script: a sequence of absorptions. Does the response to the axion phase accumulate?
# Model of Paper 62 (carpisma62.py), one event after another along one trajectory:
#   event i in its own units (V0_i = 1, radiation a^-4, start at a = 0.02, release at a_p, absorption at y = 0);
#   the axion state (alpha, d alpha/dt) is carried from the absorption of event i to the start of event i+1;
#   the reservoir of event i+1 is V0_{i+1} = (0.02)^4 x radiation density after event i (a later, lower-energy event),
#   so that every event has the same history in its own units (energies scale by lam, times by lam^-1/2).
#   variant A: V = [1 + eta cos(alpha - nu_i)] v(y);  variant B: V = v(y) + 4 eta y(1-y) cos(alpha - nu_i)
#   L_total(alpha0) = sum_i ln X_i;  T = 1 + L_a/(4N'),  f_NL = [f0 + 5 L_aa/(24 N'^2)]/T^2
import numpy as np, sys, itertools
from multiprocessing import Pool
from scipy.integrate import solve_ivp
out = []
def p_(s=""):
    print(s); out.append(s); sys.stdout.flush()
AS = 3.0; F2 = 1/(2*AS**2); N1 = 0.0615; NP = -N1; LO, HI = -11.1, 9.3; AI = 0.02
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
    lam = AI**4 * X*a**-4            # energy unit of the next event in units of this one
    return np.log(X), al, ald/np.sqrt(lam), s1.t[-1]
def sequence(alpha0, nus, eta, a_p, om, var, tps=None):
    al, ald = alpha0, 0.0; L = 0.0; ts = []; Ls = []
    for i, nu in enumerate(nus):
        l, al, ald, t1 = event(al, ald, nu, eta, a_p, om, var, None if tps is None else tps[i])
        L += l; ts.append(t1); Ls.append(l)
    return L, ts, al, Ls
def derivs(args):
    var, n, a_p, om, rule, eta, db, seed = args
    alpha0 = np.pi/2
    if seed is None: nus = [alpha0 - db]*n
    else:
        rng = np.random.default_rng(seed); nus = list(alpha0 - db - rng.uniform(0, 2*np.pi, n)); nus[0] = alpha0 - db
    L0, ts, alf, Ls = sequence(alpha0, nus, eta, a_p, om, var)
    tps = ts if rule == "t" else None
    h = 2e-3; LL = [sequence(alpha0 + k*h, nus, eta, a_p, om, var, tps)[0] for k in (-2, -1, 0, 1, 2)]
    La = (LL[0] - 8*LL[1] + 8*LL[3] - LL[4])/(12*h); Laa = (-LL[0] + 16*LL[1] - 30*LL[2] + 16*LL[3] - LL[4])/(12*h*h)
    return args, L0, alf - alpha0, La, Laa, Ls[0], Ls[-1]
def TF(La, Laa, f0=-2.7):
    T = 1 + La/(4*NP); return T, (f0 + 5*Laa/(24*NP**2))/T**2
PH = tuple(np.pi*k/4 for k in range(8))
if __name__ == "__main__":
    pool = Pool(2)
    cases = ((1, 2.87), (4, 1.23), (7, 1.0), (13, 0.78))       # (number of events, release in own units)
    p_("Sequences of absorptions: n events with the same history in their own units; one event with release at 2.87 for comparison.")
    p_("A_s = %.0f, n1 = %.4f, f0 = -2.7; |T-1| < 0.1 needs |L_a| < %.4f; 8 relative phases db (first event), linear shape." % (AS, N1, 0.4*N1))
    p_()
    SEEDS = {30.0: tuple(range(1, 9)), 1.0: (1, 2)}        # independent brane phases: 8 draws for fast travel, 2 for slow
    grid = list(itertools.product("AB", cases, (30.0, 1.0), ("rho", "t"), (0.002, 0.007, 0.02), PH, (None,) + SEEDS[30.0]))
    grid = [(g[0], g[1][0], g[1][1], g[2], g[3], g[4], g[5], g[6]) for g in grid if not (g[1][0] == 1 and g[6] is not None) and (g[6] is None or g[6] in SEEDS[g[2]])]
    res = pool.map(derivs, grid, chunksize=4)
    p_("1. Linear response (eta = 0.002): largest |L_a|/eta over the phases, and the eta at which |T-1| = 0.1 if the response stayed linear")
    p_("   var  travel  rule   n   X_total(range)        phases of later branes   max|L_a|/eta   eta(|T-1|=0.1)   max|L_aa|/eta   drift of alpha (rad, max)")
    summ = {}; rmsS = {}
    for var in "AB":
        for om in (30.0, 1.0):
            for rule in ("rho", "t"):
                for n, a_p in cases:
                    for lab, seeds in (("same", (None,)), ("random", SEEDS[om])):
                        if n == 1 and lab == "random": continue
                        S = [r for r in res if r[0][0] == var and r[0][1] == n and r[0][3] == om and r[0][4] == rule and r[0][5] == 0.002 and r[0][7] in seeds]
                        mLa = max(abs(r[3]) for r in S)/0.002; mLaa = max(abs(r[4]) for r in S)/0.002; rmsS[(var, om, rule, n, lab)] = np.sqrt(np.mean([r[3]**2 for r in S]))/0.002
                        Xs = [np.exp(r[1]) for r in S]; dr = max(abs(r[2]) for r in S)
                        summ[(var, om, rule, n, lab)] = mLa
                        p_("   %s    %-5s   %-4s  %2d   %9.3g-%-9.3g   %-22s   %9.3f      %8.5f        %9.2f       %.2e" % (var, "fast" if om == 30 else "slow", rule, n, min(Xs), max(Xs), lab, mLa, 0.4*N1/mLa, mLaa, dr))
    p_()
    p_("2. Ratio of the response of n events to that of one event of the same kind (max|L_a|, eta = 0.002)")
    for var in "AB":
        for om in (30.0, 1.0):
            for rule in ("rho", "t"):
                base = summ[(var, om, rule, 1, "same")]
                p_("   %s %-4s %-4s: " % (var, "fast" if om == 30 else "slow", rule) + "; ".join("n=%d %s: %.2f" % (n, lab, summ[(var, om, rule, n, lab)]/base) for n, a_p in cases[1:] for lab in ("same", "random")))
    p_("   rms of L_a/eta over phases (and draws), fast travel, rule rho:  " + "; ".join("%s n=%d %s: %.3f" % (var, n, lab, rmsS[(var, 30.0, "rho", n, lab)]) for var in "AB" for n, a_p in cases for lab in ("same", "random") if (var, 30.0, "rho", n, lab) in rmsS))
    p_()
    p_("2b. Sum rule for variant A, fast travel, frozen axion: L_a = -eta sin(db) sum_i (1 - 1/X_i); for n equal events of total X: n (1 - X^(-1/n)) -> ln X")
    for r in res:
        a = r[0]
        if a[0] == "A" and a[3] == 30.0 and a[4] == "rho" and a[5] == 0.002 and abs(a[6]-np.pi/2) < 1e-9 and a[7] is None:
            Xf = np.exp(r[5]); p_("   n = %2d: numerical -L_a/eta = %.3f;  n (1 - 1/X_event) = %.3f;  ln X_total = %.3f" % (a[1], -r[3]/a[5], a[1]*(1-1/Xf), r[1]))
    p_()
    p_("3. Per-event response inside a sequence (same phases, eta = 0.002, db = pi/2): first and last event multiplication, drift of the axion")
    for r in res:
        a = r[0]
        if a[5] == 0.002 and abs(a[6]-np.pi/2) < 1e-9 and a[7] is None and a[4] == "rho":
            p_("   %s %-4s n=%2d: X_first = %.4f, X_last = %.4f, X_total = %.4g, alpha drift = %+.3e, L_a = %+.3e, L_aa = %+.3e" % (a[0], "fast" if a[3] == 30 else "slow", a[1], np.exp(r[5]), np.exp(r[6]), np.exp(r[1]), r[2], r[3], r[4]))
    p_()
    p_("4. Pass / fail at finite coupling: every phase (and both seeds) inside Planck and |T-1| < 0.1, f0 = -2.7")
    p_("   var  travel  rule   n   phases    eta=0.002        eta=0.007        eta=0.02      (P = Planck, T = amplitude)")
    for var in "AB":
        for om in (30.0, 1.0):
            for rule in ("rho", "t"):
                for n, a_p in cases:
                    for lab, seeds in (("same", (None,)), ("random", SEEDS[om])):
                        if n == 1 and lab == "random": continue
                        cells = []
                        for eta in (0.002, 0.007, 0.02):
                            S = [TF(r[3], r[4]) for r in res if r[0][0] == var and r[0][1] == n and r[0][3] == om and r[0][4] == rule and r[0][5] == eta and r[0][7] in seeds]
                            P = all(T > 0 and LO < f < HI for T, f in S); Tt = all(abs(T-1) < 0.1 for T, f in S)
                            cells.append("%s%s  T %.2f..%.2f" % ("P" if P else "-", "T" if Tt else "-", min(T for T, f in S), max(T for T, f in S)))
                        p_("   %s    %-5s   %-4s  %2d   %-7s  " % (var, "fast" if om == 30 else "slow", rule, n, lab) + "   ".join(cells))
    open(__file__.replace(".py", "_cikti.txt"), "w").write("\n".join(out) + "\n")
