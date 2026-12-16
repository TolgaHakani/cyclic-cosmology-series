# Paper 65: a mobile brane phase. One absorption of the toy model of Papers 62-64 in which the phase nu of the brane is
# dynamical, with kinetic term (1/2) f_nu^2 (d nu/dt)^2, f_nu = r f_alpha (Paper 62, Section "A mobile brane phase").
# The potential depends on Delta = alpha - nu only, so f_alpha^2 a^3 d alpha/dt + f_nu^2 a^3 d nu/dt is conserved and
#     alpha - alpha_0 = -r^2 (nu - nu_0) = [r^2/(1+r^2)] (Delta - Delta_0)
# up to the absorption: the relative phase moves with the reduced constant f_alpha^2 r^2/(1+r^2), and the axion takes the
# share r^2/(1+r^2) of its motion. After the absorption the brane is gone and the axion drifts freely (Paper 63, Eq. (3.3)).
# Output per history: X, T = 1 + L_a/(4N'), f_NL, J = d alpha_f/d alpha_0 (nu_0 fixed), alpha_f - alpha_0, F_iso,
# Delta at the absorption, and the two checks of the conservation law.
import numpy as np, sys
from multiprocessing import Pool
from scipy.integrate import solve_ivp
out = []
def p_(s=""):
    print(s); out.append(s); sys.stdout.flush()
AS = 3.0; F2 = 1/(2*AS**2); N1 = 0.0615; NP = -N1; LO, HI, F0 = -11.1, 9.3, -2.7; AI = 0.02; A0 = np.pi/2
def event(al0, nu0, eta, a_p, om, var, r, t_p=None):
    """r = None: fixed brane phase. Returns ln X, alpha_c, asymptotic drift, release time, nu_c, momentum check."""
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
    t0 = AI**2*np.sqrt(3)/2; u0 = [np.log(AI), 1.0, 0.0, al0, 0.0, nu0, 0.0]
    if t_p is None:
        ev = lambda t, u: u[0] - np.log(a_p); ev.terminal = True
        s1 = solve_ivp(lambda t, u: rhs(t, u, True), [t0, 1e4], u0, events=ev, **kw)
    else:
        s1 = solve_ivp(lambda t, u: rhs(t, u, True), [t0, t_p], u0, **kw)
    ev2 = lambda t, u: u[1]; ev2.terminal = True; ev2.direction = -1
    s2 = solve_ivp(lambda t, u: rhs(t, u, False), [s1.t[-1], s1.t[-1]+1e4], s1.y[:, -1], events=ev2, **kw)
    if not (s1.success and s2.success and len(s2.t_events[0]) == 1): raise RuntimeError("integration did not end at the absorption")
    lna, y, yd, al, ald, nu, nud = s2.y[:, -1]; a = np.exp(lna); X = 1 + 0.5*mu*yd*yd*a**4
    K = 0.5*F2*ald*ald*a**6                       # only the axion survives the absorption
    tail = ald*np.sqrt(3)*a**3*(np.arcsinh(np.sqrt(K)/(np.sqrt(X)*a))/np.sqrt(K) if K > 1e-30 else 1/(np.sqrt(X)*a))
    mom = (F2*ald + G2*nud)*a**3 if dyn else 0.0
    return np.log(X), al, tail, s1.t[-1], nu, mom
def point(args):
    var, a_p, om, eta, db, r = args; nu0 = A0 - db
    e0 = event(A0, nu0, eta, a_p, om, var, r)
    h = 2e-3; R = [event(A0 + k*h, nu0, eta, a_p, om, var, r) for k in (-2, -1, 1, 2)]
    D = lambda i: (R[0][i] - 8*R[1][i] + 8*R[2][i] - R[3][i])/(12*h)
    Laa = (-R[0][0] + 16*R[1][0] - 30*e0[0] + 16*R[2][0] - R[3][0])/(12*h*h)
    La = D(0); Jc = D(1); J = Jc + D(2); T = 1 + La/(4*NP); f = (F0 + 5*Laa/(24*NP**2))/T**2
    af = e0[1] + e0[2]; Dc = e0[1] - e0[4]
    chk = ((e0[1]-A0) + r*r*(e0[4]-nu0)) if r is not None else 0.0
    return args, np.exp(e0[0]), T, f, J, Jc, af - A0, abs(T/J*np.tan(af/2)), Dc, e0[1]-A0, chk, e0[5]
RS = (None, 3.0, 1.0, 0.3, 0.1, 0.03)
PH = tuple(np.pi*k/8 for k in range(16))
rl = lambda r: "fixed" if r is None else "%g" % r
if __name__ == "__main__":
    pool = Pool(2)
    grid = [(v, 2.87, 30.0, e, db, r) for v in "AB" for r in RS for e in (2e-5, 0.002, 0.0185) for db in PH]
    res = pool.map(point, grid, chunksize=4)
    G = lambda v, r, e: [x for x in res if x[0][0] == v and x[0][5] == r and x[0][3] == e]
    p_("Mobile brane phase, one absorption (fast travel omega = 30, release at a = 2.87 at fixed radiation density, alpha_0 = pi/2)")
    p_("kappa = eta (1+r^2)/(r^2 f_alpha^2): squared frequency of the relative phase in units of the reservoir (fixed brane: eta/f_alpha^2)")
    p_()
    p_("1. Conservation law: max |alpha_c - alpha_0 + r^2 (nu_c - nu_0)| and max |total momentum| over all histories with a mobile phase")
    M = [x for x in res if x[0][5] is not None]
    p_("   %.2e   %.2e   (%d histories)" % (max(abs(x[10]) for x in M), max(abs(x[11]) for x in M), len(M)))
    p_()
    p_("2. Linear regime (eta = 2e-5): kD = (J-1)/eta at Delta_0 = 0, kT = (T-1)/eta at Delta_0 = pi/2, and the same from the drift at pi/2")
    p_("   var   r       kappa        kD(J)      kD(drift)    kT")
    for v in "AB":
        for r in RS:
            S = {round(x[0][4]/(np.pi/8)): x for x in G(v, r, 2e-5)}; kap = 2e-5*((1+r*r)/(r*r) if r else 1)/F2
            p_("   %s    %-6s  %.3e   %9.4f   %9.4f   %8.4f" % (v, rl(r), kap, (S[0][4]-1)/2e-5, S[4][6]/2e-5, (S[4][2]-1)/2e-5))
    p_()
    p_("3. Ranges over sixteen phases: J, T, drift, F_iso; phases that pass both curvature tests of Paper 62 and F_iso among them")
    p_("   var   r       eta      kappa      J min..max           T min..max         drift min..max      F_iso min..max     pass   F_iso passing   1/(1+r^2)")
    for v in "AB":
        for e in (0.002, 0.0185):
            for r in RS:
                O = np.array([x[1:] for x in G(v, r, e)]); ok = (abs(O[:, 1]-1) < 0.1) & (O[:, 2] > LO) & (O[:, 2] < HI); kap = e*((1+r*r)/(r*r) if r else 1)/F2
                p_("   %s    %-6s  %-7g  %8.3f   %8.4f..%-8.4f  %7.4f..%-7.4f  %+8.4f..%-+8.4f  %7.4f..%-7.4f  %2d/16  %-15s  %s" % (v, rl(r), e, kap, O[:, 3].min(), O[:, 3].max(), O[:, 1].min(), O[:, 1].max(), O[:, 5].min(), O[:, 5].max(), O[:, 6].min(), O[:, 6].max(), ok.sum(), ("%.3f..%.3f" % (O[ok, 6].min(), O[ok, 6].max())) if ok.any() else "-", ("%.4f" % (1/(1+r*r))) if r else "-"))
    p_()
    p_("4. Phase by phase, variant A, eta = 0.0185: J, T, drift, relative phase at the absorption (mod 2 pi, in units of pi)")
    for r in RS:
        p_("   r = %s" % rl(r))
        for x in sorted(G("A", r, 0.0185), key=lambda x: x[0][4]):
            p_("     Delta_0/pi = %.3f   J = %9.4f   T = %7.4f   drift = %+8.4f   F_iso = %8.4f   Delta_c/pi = %+.4f" % (x[0][4]/np.pi, x[4], x[2], x[6], x[7], ((x[8]+np.pi) % (2*np.pi) - np.pi)/np.pi))
    np.savez(__file__.replace(".py", "_tarama.npz"), key=np.array([str(x[0]) for x in res]), val=np.array([x[1:] for x in res], float))
    open(__file__.replace(".py", "_cikti.txt"), "w").write("\n".join(out) + "\n")
