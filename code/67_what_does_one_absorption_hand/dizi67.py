# Paper 67: sequences of absorptions with mobile brane phases, at the fixed unmodulated dilution of Paper 64, for the two
# energy-conserving matchings of Paper 65:
#   M1  the kinetic energy of the brane phase goes to radiation, the axion velocity is continuous
#   M2  the whole shift charge goes to the axion, d alpha/dt (after) = d alpha/dt + r^2 d nu/dt, the rest to radiation
# Model of Papers 62-65 (V_0 = 1, a_i = 0.02, mu = 1/omega^2, f_alpha^2 = 1/18, f_nu = r f_alpha). Every brane brings its
# own phase nu_i at rest; the axion state (alpha, d alpha/dt) is handed from one event to the next with the prescription
# of Paper 62 (the next event starts at a_i in its own units, velocities rescaled by 1/sqrt(lambda), lambda = a_i^4 X/a_c^4).
# Together with every history its first variation with respect to the initial axion phase is integrated (tangent
# equation, complex-step Jacobian-vector product, event corrections), so that L_alpha = d ln X/d alpha_0 and
# J = d alpha_f/d alpha_0 are exact; L_alpha_alpha is a five-point difference of L_alpha (step 5e-5, repeated with 1e-4).
import numpy as np, sys, os
from multiprocessing import Pool
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
out = []
def p_(s=""):
    print(s); out.append(s); sys.stdout.flush()
AS = 3.0; F2 = 1/(2*AS**2); N1 = 0.0615; NP = -N1; LO, HI, F0 = -11.1, 9.3, -2.7; AI = 0.02; A0 = np.pi/2; OM = 30.0; EPS = 1e-30
def rhs(u, held, eta, mu, var, G2):
    lna, y, yd, al, ald, nu, nud = u; a = np.exp(lna); c = np.cos(al-nu); s = np.sin(al-nu); dyn = G2 is not None
    if held: v, dv = 1.0, 0.0
    else:    v, dv = y, 1.0
    if var == "A": V = (1+eta*c)*v; Vy = (1+eta*c)*dv; Va = -eta*s*v
    else:          w = 4*y*(1-y); V = v + eta*w*c; Vy = dv + eta*4*(1-2*y)*c; Va = -eta*w*s
    H = np.sqrt((a**-4 + 0.5*mu*yd*yd + 0.5*F2*ald*ald + (0.5*G2*nud*nud if dyn else 0.0) + V)/3)
    z = 0*H
    return np.array([H, z if held else yd, z if held else -3*H*yd - Vy/mu, ald, -3*H*ald - Va/F2, nud if dyn else z, (-3*H*nud + Va/G2) if dyn else z])
def aug(t, w, held, eta, mu, var, G2):
    u = w[:7]; v = w[7:]; sc = EPS/max(1.0, np.abs(v).max()); f = rhs(u + 1j*sc*v, held, eta, mu, var, G2)
    return np.concatenate([f.real, f.imag/sc])
def gz(z2):
    if abs(z2) < 1e-6: return 1 - z2/6 + 3*z2*z2/40
    z = np.sqrt(z2); return np.arcsinh(z)/z
def closing(u, mu, r, G2, match):
    """ln X, alpha_c, velocity handed to the next event (its units), asymptotic drift after this absorption."""
    lna, y, yd, al, ald, nu, nud = u; a = np.exp(lna); Ky = 0.5*mu*yd*yd; Ka = 0.5*F2*ald*ald; Kn = 0.5*G2*nud*nud if G2 is not None else 0.0
    if match == 2 and G2 is not None: aout = ald + r*r*nud
    else: aout = ald
    X = 1 + a**4*(Ky + Kn + Ka - 0.5*F2*aout*aout) if (match == 2 and G2 is not None) else 1 + a**4*(Ky + Kn)
    lam = AI**4*X*a**-4; Ko = 0.5*F2*aout*aout
    tail = aout*np.sqrt(3)*a*a/np.sqrt(X)*gz(Ko*a**4/X)
    return np.log(X), al, aout/np.sqrt(lam), tail
def event(al0, ald0, nu0, v0, eta, a_p, var, r, match):
    """v0 = (d alpha_in, d alpha'_in). Returns values and their variations: (lnX, alpha_c, alpha'_next, tail), each (value, d), Delta_c, a_c."""
    mu = 1.0/OM**2; G2 = None if r is None else r*r*F2
    kw = dict(method="DOP853", rtol=1e-10, atol=1e-13)
    w0 = np.array([np.log(AI), 1.0, 0.0, al0, ald0, nu0, 0.0, 0, 0, 0, v0[0], v0[1], 0, 0], float)
    ev = lambda t, w: w[0] - np.log(a_p); ev.terminal = True
    s1 = solve_ivp(lambda t, w: aug(t, w, True, eta, mu, var, G2), [0, 1e4], w0, events=ev, **kw)
    w = s1.y[:, -1].copy(); f = rhs(w[:7], True, eta, mu, var, G2); w[7:] -= f*w[7]/f[0]; w[0] = np.log(a_p)
    ev2 = lambda t, w: w[1]; ev2.terminal = True; ev2.direction = -1
    s2 = solve_ivp(lambda t, w: aug(t, w, False, eta, mu, var, G2), [0, 1e4], w, events=ev2, **kw)
    if not (s1.success and s2.success and len(s2.t_events[0]) == 1): raise RuntimeError("integration did not end at the absorption")
    w = s2.y[:, -1].copy(); f = rhs(w[:7], False, eta, mu, var, G2); w[7:] -= f*w[8]/f[1]; w[1] = 0.0
    u = w[:7]; v = w[7:]; sc = EPS/max(1.0, np.abs(v).max()); c = closing(u + 1j*sc*v, mu, r, G2, match)
    return [(x.real, x.imag/sc) for x in c], u[3] - u[5], np.exp(u[0])
def sequence(alpha0, nus, eta, a_p, var, r, match):
    """Returns ln X, dlnX/dalpha_0, alpha_f, J, list of Delta_c, largest |velocity handed over|."""
    al, ald, v, L, dL, Dc, vmax = alpha0, 0.0, (1.0, 0.0), 0.0, 0.0, [], 0.0
    for nu in nus:
        (l, a_, n_, t_), dc, ac = event(al, ald, nu, v, eta, a_p, var, r, match)
        L += l[0]; dL += l[1]; al = a_[0]; ald = n_[0]; v = (a_[1], n_[1]); Dc.append(dc); vmax = max(vmax, abs(ald))
    return L, dL, al + t_[0], a_[1] + t_[1], Dc, vmax
def lnX1(a_p): return event(A0, 0.0, 0.0, (0.0, 0.0), 0.0, a_p, "A", None, 1)[0][0][0]
def tests(nus, eta, a_p, var, r, match, h=5e-5):
    """f_NL uses a five-point difference of L_alpha with step h; the last entry repeats it with step 2h (step control)."""
    L, dL, af, J, Dc, vmax = sequence(A0, nus, eta, a_p, var, r, match)
    R = {k: sequence(A0 + k*h, nus, eta, a_p, var, r, match)[1] for k in (-4, -2, -1, 1, 2, 4)}
    L2 = (R[-2] - 8*R[-1] + 8*R[1] - R[2])/(12*h); L2c = (R[-4] - 8*R[-2] + 8*R[2] - R[4])/(24*h)
    T = 1 + dL/(4*NP); f = (F0 + 5*L2/(24*NP**2))/T**2; fc = (F0 + 5*L2c/(24*NP**2))/T**2
    return np.exp(L), T, f, J, af - A0, abs(T/J*np.tan(af/2)), vmax, max(abs((d % (2*np.pi)) - np.pi) for d in Dc), fc
def run(args):
    var, n, a_p, eta, r, match, kind, par = args
    if kind == "c": nus = [A0 - par]*n
    else:
        rng = np.random.default_rng(1000*n + par); nus = list(A0 - rng.uniform(0, 2*np.pi, n))
    return args, tests(nus, eta, a_p, var, r, match)
NS = (1, 4, 7, 13); RS = (None, 1.0, 0.3, 0.1, 0.03); NSET = 48
rl = lambda r: "fixed" if r is None else "%g" % r
if __name__ == "__main__":
    part = sys.argv[1] if len(sys.argv) > 1 else "i"
    lt = lnX1(2.87); AP = {n: (2.87 if n == 1 else brentq(lambda a: lnX1(a) - lt/n, 0.03, 2.87, xtol=1e-10)) for n in NS}
    pool = Pool(os.cpu_count()); MS = lambda r: (1,) if r is None else (1, 2)
    if part == "l":      # linear regime, coherent phases
        e = 2e-5; jobs = [(v, n, AP[n], e, r, m, "c", d) for v in "AB" for n in NS for r in (None, 1.0, 0.3) for m in MS(r) for d in (0.0, np.pi/2)]
        R = dict(pool.map(run, jobs, chunksize=2))
        p_("Linear regime (eta = 2e-5), coherent brane phases: k_D = (J-1)/eta at Delta = 0, k_T = (T-1)/eta at Delta = pi/2; n k_D1, n k_T1 use the one-event values at the same a_p")
        p_("  var   n    a_p        r      match   k_D        n k_D1     ratio    k_T        n k_T1     ratio    largest rescaled exit velocity")
        for v in "AB":
            for r in (None, 1.0, 0.3):
                for m in MS(r):
                    for n in NS:
                        x = R[(v, n, AP[n], e, r, m, "c", 0.0)]; y = R[(v, n, AP[n], e, r, m, "c", np.pi/2)]
                        x1 = run((v, 1, AP[n], e, r, m, "c", 0.0))[1]; y1 = run((v, 1, AP[n], e, r, m, "c", np.pi/2))[1]
                        kD, kT, kD1, kT1 = (x[3]-1)/e, (y[1]-1)/e, (x1[3]-1)/e, (y1[1]-1)/e
                        p_("  %s    %2d   %.6f  %-6s  M%d     %9.4f  %9.4f  %.4f   %9.4f  %9.4f  %.4f   %.2e" % (v, n, AP[n], rl(r), m, kD, n*kD1, kD/(n*kD1), kT, n*kT1, kT/(n*kT1), y[6]))
    else:
        jobs = [(v, n, AP[n], 0.0185, r, m, "i", s) for v in "A" for n in NS for r in RS for m in MS(r) for s in range(NSET)]
        res = pool.map(run, jobs, chunksize=2)
        import pickle; pickle.dump((AP, res), open(__file__.replace(".py", "_i_tarama.pkl"), "wb"))
        p_("Sequences with mobile brane phases at fixed unmodulated dilution X = %.4f (variant A, omega = 30, eta = 0.0185, alpha_0 = pi/2), %d sets of independent brane phases per row" % (np.exp(lt), NSET))
        p_("pass = sets with |T-1| < 0.1 and -11.1 < f_NL < 9.3 (in brackets: the same count with the doubled difference step); off = median over sets of the largest distance of Delta at an absorption from pi;")
        p_("v = largest rescaled exit velocity of an event (the exit of the last event included); step = largest |f_NL(h) - f_NL(2h)|/(1 + |f_NL(h)|) over the sets, h = 5e-5")
        p_("   n    a_p       r      match   T min..max          f_NL min..max           J median   J min..max             F_iso median  min..max            pass         off      max v      step")
        for n in NS:
            for r in RS:
                for m in MS(r):
                    O = np.array([x[1] for x in res if x[0][1] == n and x[0][4] == r and x[0][5] == m]); ok = (abs(O[:, 1]-1) < 0.1) & (O[:, 2] > LO) & (O[:, 2] < HI)
                    p_("  %2d   %.6f  %-6s  M%d     %.4f..%-7.4f  %+10.4g..%-+10.4g  %8.4f   %9.4g..%-9.4g  %8.4f   %9.4g..%-9.4g  %2d/%d (%2d)   %.4f   %.2e   %.1e" % (n, AP[n], rl(r), m, O[:, 1].min(), O[:, 1].max(), O[:, 2].min(), O[:, 2].max(), np.median(O[:, 3]), O[:, 3].min(), O[:, 3].max(), np.median(O[:, 5]), O[:, 5].min(), O[:, 5].max(), ok.sum(), NSET, ((abs(O[:, 1]-1) < 0.1) & (O[:, 8] > LO) & (O[:, 8] < HI)).sum(), np.median(O[:, 7]), O[:, 6].max(), (abs(O[:, 2]-O[:, 8])/(1+abs(O[:, 2]))).max()))
    open(__file__.replace(".py", "_%s_cikti.txt" % part), "w").write("\n".join(out) + "\n")
