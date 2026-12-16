# Paper 65: sequences of absorptions with mobile brane phases, at the fixed unmodulated dilution of Paper 64.
# Every brane brings its own phase nu_i (at rest, f_nu = r f_alpha); the axion state (alpha, d alpha/dt) is carried over
# with the matching of Paper 62. Relaxed regime (kappa = eta(1+r^2)/(r^2 f^2) large against H^2 at the release): the
# relative phase settles at the minimum Delta = pi, so that per event
#     alpha_out = alpha_in + s (pi + nu_i - alpha_in),  s = r^2/(1+r^2)   ->   J = (1 - s)^n = (1 + r^2)^(-n),  T = 1.
import numpy as np, sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from multiprocessing import Pool
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
out = []
def p_(s=""):
    print(s); out.append(s); sys.stdout.flush()
AS = 3.0; F2 = 1/(2*AS**2); N1 = 0.0615; NP = -N1; LO, HI, F0 = -11.1, 9.3, -2.7; AI = 0.02; A0 = np.pi/2; OM = 30.0
def event(al0, ald0, nu0, eta, a_p, om, var, r):
    mu = 1.0/om**2; dyn = r is not None; G2 = r*r*F2 if dyn else 1.0
    def rhs(t, u, held):
        lna, y, yd, al, ald, nu, nud = u; a = np.exp(lna); c = np.cos(al-nu); s = np.sin(al-nu)
        if held: v, dv = 1.0, 0.0
        else:    v, dv = y, 1.0
        if var == "A": V = (1+eta*c)*v; Vy = (1+eta*c)*dv; Va = -eta*s*v
        else:          w = 4*y*(1-y); V = v + eta*w*c; Vy = dv + eta*4*(1-2*y)*c; Va = -eta*w*s
        H = np.sqrt((a**-4 + 0.5*mu*yd*yd + 0.5*F2*ald*ald + (0.5*G2*nud*nud if dyn else 0.0) + V)/3)
        return [H, 0.0 if held else yd, 0.0 if held else -3*H*yd - Vy/mu, ald, -3*H*ald - Va/F2, nud if dyn else 0.0, (-3*H*nud + Va/G2) if dyn else 0.0]
    kw = dict(method="DOP853", rtol=1e-11, atol=1e-13)
    t0 = AI**2*np.sqrt(3)/2; u0 = [np.log(AI), 1.0, 0.0, al0, ald0, nu0, 0.0]
    ev = lambda t, u: u[0] - np.log(a_p); ev.terminal = True
    s1 = solve_ivp(lambda t, u: rhs(t, u, True), [t0, 1e4], u0, events=ev, **kw)
    ev2 = lambda t, u: u[1]; ev2.terminal = True; ev2.direction = -1
    s2 = solve_ivp(lambda t, u: rhs(t, u, False), [s1.t[-1], s1.t[-1]+1e4], s1.y[:, -1], events=ev2, **kw)
    if not (s1.success and s2.success and len(s2.t_events[0]) == 1): raise RuntimeError("integration did not end at the absorption")
    lna, y, yd, al, ald, nu, nud = s2.y[:, -1]; a = np.exp(lna); X = 1 + 0.5*mu*yd*yd*a**4
    lam = AI**4*X*a**-4; K = 0.5*F2*ald*ald*a**6
    tail = ald*np.sqrt(3)*a**3*(np.arcsinh(np.sqrt(K)/(np.sqrt(X)*a))/np.sqrt(K) if K > 1e-30 else 1/(np.sqrt(X)*a))
    return np.log(X), al, ald/np.sqrt(lam), tail, al - nu
def sequence(alpha0, nus, eta, a_p, var, r):
    al, ald, L, Dc = alpha0, 0.0, 0.0, []
    for nu in nus:
        l, al, ald, tail, dc = event(al, ald, nu, eta, a_p, OM, var, r); L += l; Dc.append(dc)
    return L, al + tail, Dc
def lnX1(a_p): return event(A0, 0.0, 0.0, 0.0, a_p, OM, "A", None)[0]
def run(args):
    var, n, a_p, eta, r, kind, par = args
    if kind == "c": nus = [A0 - par]*n
    else:
        rng = np.random.default_rng(1000*n + par); nus = list(A0 - rng.uniform(0, 2*np.pi, n))
    L0, af, Dc = sequence(A0, nus, eta, a_p, var, r)
    h = 2e-3; R = [sequence(A0 + k*h, nus, eta, a_p, var, r) for k in (-2, -1, 1, 2)]
    D = lambda i: (R[0][i] - 8*R[1][i] + 8*R[2][i] - R[3][i])/(12*h)
    Laa = (-R[0][0] + 16*R[1][0] - 30*L0 + 16*R[2][0] - R[3][0])/(12*h*h)
    T = 1 + D(0)/(4*NP); f = (F0 + 5*Laa/(24*NP**2))/T**2; J = D(1)
    s = r*r/(1+r*r) if r else 0.0; ap = A0                     # relaxed-regime prediction of the final phase
    for nu in nus:
        d0 = (ap - nu) % (2*np.pi); ap = ap + s*(np.pi - d0)
    worst = max(abs((d + np.pi) % (2*np.pi) - np.pi) for d in [x - np.pi for x in Dc])      # largest distance of Delta_c from pi
    return args, np.exp(L0), T, f, J, af - A0, abs(T/J*np.tan(af/2)), ap - A0, worst
NS = (1, 4, 7, 13); RS = (None, 1.0, 0.3, 0.1, 0.03)
rl = lambda r: "fixed" if r is None else "%g" % r
if __name__ == "__main__":
    lt = lnX1(2.87); AP = {n: (2.87 if n == 1 else brentq(lambda a: lnX1(a) - lt/n, 0.03, 2.87, xtol=1e-10)) for n in NS}
    pool = Pool(2)
    jobs = [(v, n, AP[n], 0.0185, r, "i", s) for v in "AB" for n in NS for r in RS for s in range(16)]
    res = pool.map(run, jobs, chunksize=2)
    p_("Sequences with mobile brane phases at fixed unmodulated dilution X = %.3f (omega = 30, eta = 0.0185, alpha_0 = pi/2)" % np.exp(lt))
    p_("16 sets of independent initial brane phases per row (for n = 1 the single phase is random)")
    p_("kappa = eta (1+r^2)/(r^2 f^2);  H_p^2 = (1 + a_p^-4)/3 at the release;  J_rel = (1+r^2)^(-n);  'off' = largest distance of Delta at an absorption from pi (median over sets)")
    p_("  var   n    a_p     r      kappa   H_p^2     J median   J min..max           J_rel     T min..max         F_iso median  min..max           pass   off(med)  |drift - relaxed| med")
    for v in "AB":
        for n in NS:
            for r in RS:
                O = np.array([x[1:] for x in res if x[0][:2] == (v, n) and x[0][4] == r]); ok = (abs(O[:, 1]-1) < 0.1) & (O[:, 2] > LO) & (O[:, 2] < HI)
                kap = 0.0185*((1+r*r)/(r*r) if r else 1)/F2
                p_("  %s    %2d   %.3f  %-6s %7.2f  %6.3f   %8.4f   %8.4f..%-8.4f   %s   %6.4f..%-6.4f   %8.4f   %8.4f..%-8.4f  %2d/16  %s  %s" % (v, n, AP[n], rl(r), kap, (1+AP[n]**-4)/3, np.median(O[:, 3]), O[:, 3].min(), O[:, 3].max(), ("%6.4f" % (1+r*r)**(-n)) if r else "   -  ", O[:, 1].min(), O[:, 1].max(), np.median(O[:, 5]), O[:, 5].min(), O[:, 5].max(), ok.sum(), ("%7.4f" % np.median(O[:, 7])) if r else "   -   ", ("%8.4f" % np.median(abs(O[:, 4]-O[:, 6]))) if r else "    -   "))
    np.savez(__file__.replace(".py", "_tarama.npz"), key=np.array([str(x[0]) for x in res]), val=np.array([x[1:] for x in res], float))
    open(__file__.replace(".py", "_cikti.txt"), "w").write("\n".join(out) + "\n")
