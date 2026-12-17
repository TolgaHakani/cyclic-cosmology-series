"""Paper 73: checks requested by the second system.
(a) free regime after the surface (V = grad V = 0) with radiation: full integration against the closed geodesic solution;
(b) energy-conserving matching: a fraction f of the radial kinetic energy becomes radiation;
(c) full potential, r = 1000, long run: F, p_alpha, source integral, charges.
Usage: python3 dogrula73.py
"""
import sys, numpy as np, tam68 as m, f70
from scipy.integrate import solve_ivp
Bv, rho_i, XS = 1e-7, 0.01, 0.05
out = []
def p_(s=""):
    print(s); out.append(s); sys.stdout.flush(); open("dogrula73_cikti.txt", "w").write("\n".join(out) + "\n")
def surface(th):
    ev = lambda t, y: y[3] - XS; ev.direction = 1; ev.terminal = True
    q0 = [0.5 + 2*m.QQ*5e-3**2, th/m.AS, 5e-3, 0.0, rho_i, 0.0]
    y0 = [0.0] + q0 + [0.0]*6 + [0.0, 0.0, m.V(q0, Bv, 0.0, "full")]
    s = solve_ivp(lambda t, y: m.rhs(t, y, Bv, 0.0, "full"), [0, 1e10], y0, method="DOP853", rtol=1e-12, atol=1e-24, events=ev)
    assert s.status == 1 and len(s.t_events[0]) == 1, "surface not reached"
    return s.t_events[0][0], s.y_events[0][0]
def free_run(ys, rho_r0, nmax):
    """V = 0 after the surface; independent variable n = ln(A/A_s); returns states at integer n and at nmax."""
    Ns = ys[0]
    def rhs(n, y):
        qv, qd = y[1:7], y[7:13]; L = m.Lkf(*qv, *qd); H = np.sqrt((L + rho_r0*np.exp(-4*(y[0] - Ns)))/3)
        qdd = -np.array(m.accf(*qv, *qd), float) - 3*H*qd
        return np.concatenate([[H], qd, qdd, [qv[2]*qd[3], m.AS*(qd[1] - 4*m.QQ*qv[2]*qd[3]), -6*H*L]])/H
    s = solve_ivp(rhs, [0, nmax], ys, method="DOP853", rtol=1e-12, atol=1e-26, dense_output=True)
    assert s.status == 0, s.message
    return s
def closed(ys, rho_r0, b):
    """Closed geodesic solution in the complex hyperbolic plane (S, Z) with radiation; b = A/A_s (np.inf allowed)."""
    q = m.QQ; s_, sg, x, u, pr, pi_ = ys[1:7]; sd, sgd, xd, ud, prd, pid = ys[7:13]
    D = 2*s_ - 4*q*x*x; Sd = sd + 1j*sgd; Zd = xd + 1j*ud
    Ks = m.Lkf(*ys[1:7], *ys[7:13]); HK = np.sqrt(Ks/3)
    if rho_r0 > 0:
        R = rho_r0/Ks; lam = (np.arcsinh(1/np.sqrt(R)) - (0.0 if np.isinf(b) else np.arcsinh(1/(b*np.sqrt(R)))))/HK
    else:
        lam = np.log(b)/HK
    v1 = (Sd - 4*q*x*Zd)/D; v2 = np.sqrt(2*q/D)*Zd; mu = np.sqrt(abs(v1)**2 + abs(v2)**2)
    T = np.tanh(mu*lam)/mu if np.isfinite(mu*lam) else 1/mu
    dZ = np.sqrt(D/(2*q))*v2*T/(1 - v1*T); dS = D*v1*T/(1 - v1*T) + 4*q*x*dZ + q*dZ*dZ
    return m.AS*dS.imag, x + dZ.real, D*(1 - (mu*T)**2)/abs(1 - v1*T)**2
ts, ys = surface(np.pi/2); g0, d0 = f70.parts(ys); st0 = f70.st(ys, Bv)
Es = m.Lkf(*ys[1:7], *ys[7:13]) + m.V(ys[1:7], Bv, 0.0, "full")
p_("surface x = 0.05, Theta_i = pi/2: t_s = %.9e  Delta_s = %.8f  p_alpha = %.9e  F_s = %.9e  V_s/E_s = %.3e" % (ts, st0["Delta"], st0["pa"], g0 + d0, m.V(ys[1:7], Bv, 0.0, "full")/Es))
p_("\n(a) Free regime (V = 0 after the surface), rho_r = r E_s: F - F_s, numerical against closed solution")
p_("    r        n: numerical / closed (three values of n = ln A/A_s)                                                       closed, infinite time   x_inf      Delta_inf")
for r in (0.0, 1.0, 10.0, 100.0, 1000.0):
    nl = (1.0, 2.0, 3.8) if r == 0 else (4.0, 8.0, 14.0)      # without radiation Delta -> 0 at late times: stop early
    s = free_run(ys, r*Es, nl[-1]); row = "    %-6g" % r
    for n in nl:
        y = s.sol(n); g, d = f70.parts(y); row += "  n=%-4g %+.9e / %+.9e" % (n, g + d - g0 - d0, closed(ys, r*Es, np.exp(n))[0])
    if r > 0:
        Fi, xi, Di = closed(ys, r*Es, np.inf)
    else:
        q = m.QQ; D = st0["Delta"]; v1 = ((ys[7] + 1j*ys[8]) - 4*q*ys[3]*(ys[9] + 1j*ys[10]))/D; v2 = np.sqrt(2*q/D)*(ys[9] + 1j*ys[10]); mu = np.sqrt(abs(v1)**2 + abs(v2)**2); T = 1/mu
        dZ = np.sqrt(D/(2*q))*v2*T/(1 - v1*T); dS = D*v1*T/(1 - v1*T) + 4*q*ys[3]*dZ + q*dZ*dZ; Fi, xi, Di = m.AS*dS.imag, ys[3] + dZ.real, 0.0
    p_(row + "   %+.9e   %.5f   %.5f" % (Fi, xi, Di))
p_("\n(b) Energy-conserving matching at the surface: radial velocities scaled by sqrt(1 - f), rho_r = f K_rad; then free regime")
q = m.QQ; s_, sg, x, u, pr, pi_ = ys[1:7]; sd, sgd, xd, ud, prd, pid = ys[7:13]; D = st0["Delta"]; rho = np.hypot(pr, pi_)
rhod = (pr*prd + pi_*pid)/rho; thd = (pr*pid - pi_*prd)/rho**2; Dd = 2*sd - 8*q*x*xd
Krad = Dd**2/(4*D*D) + (2*q/D)*xd*xd + rhod**2; Ktot = m.Lkf(*ys[1:7], *ys[7:13])
p_("    K_rad/K_tot = %.9f   K_ang/K_tot = %.3e" % (Krad/Ktot, 1 - Krad/Ktot))
p_("    f        r_eff          F_inf - F_s (closed)   numerical at n = 14    x_inf      Delta_inf   H+/H-")
for f in (0.5, 0.9, 0.99, 0.999, 1.0):
    c = np.sqrt(1 - f); y2 = ys.copy(); rd2 = c*rhod
    y2[7] = c*sd; y2[9] = c*xd; y2[11] = rd2*pr/rho - thd*pi_; y2[12] = rd2*pi_/rho + thd*pr
    K2 = m.Lkf(*y2[1:7], *y2[7:13]); rr0 = f*Krad; Vs = m.V(ys[1:7], Bv, 0.0, "full")
    s = free_run(y2, rr0, 14.0); y = s.sol(14.0); g, d = f70.parts(y); Fi, xi, Di = closed(y2, rr0, np.inf)
    p_("    %-6g   %.6e   %+.9e      %+.9e      %.5f   %.5f   %.9f" % (f, rr0/(K2 + Vs), Fi, g + d - g0 - d0, xi, Di, np.sqrt((K2 + rr0 + Vs)/(Ktot + Vs))))
p_("\n(c) Full potential kept, external radiation r = 1000: long run (variable ln t)")
r = 1000.0; Ns = ys[0]
def rhs(lt, z):
    t = np.exp(lt); y = z[:16]; qv, qd = y[1:7], y[7:13]; L = m.Lkf(*qv, *qd)
    V = m.V(qv, Bv, 0.0, "full"); H = np.sqrt((L + V + r*Es*np.exp(-4*(y[0] - Ns)))/3)
    qdd = -np.array(m.accf(*qv, *qd), float) - 3*H*qd - 0.5*np.array(m.Gif(*qv), float) @ m.gradV(qv, Bv, 0.0, "full")
    st = f70.st(y, Bv); Th = m.AS*qv[1] - m.TAU*qv[3] + m.P*np.arctan2(qv[5], qv[4])
    return t*np.concatenate([[H], qd, qdd, [qv[2]*qd[3], m.AS*(qd[1] - 4*m.QQ*qv[2]*qd[3]), -6*H*L], [st["a3"]*st["Lam"]*np.sin(Th)]])
ns = (8, 10, 12, 14, 16, 18, 20)
evs = [(lambda nn: (lambda lt, z: z[0] - Ns - nn))(n) for n in ns]; evs[-1].terminal = True
sol = solve_ivp(rhs, [np.log(ts), np.log(ts) + 60], np.concatenate([ys, [0.0]]), method="DOP853", rtol=1e-10, atol=1e-26, events=evs)
p_("    status: %s; events found: %s" % (sol.message, [len(e) for e in sol.t_events]))
p_("    n      F - F_s          p_alpha/p_s       (p_alpha - p_s - source)/|p_alpha|   Q_A/|p_alpha|   Q_B/|p_alpha|   x         Delta     rho/|psi|   rad. share   V/rho_r")
for i, n in enumerate(ns):
    if not len(sol.y_events[i]): continue
    z = sol.y_events[i][0]; y = z[:16]; g, d = f70.parts(y); st = f70.st(y, Bv); L = m.Lkf(*y[1:7], *y[7:13]); V = m.V(y[1:7], Bv, 0.0, "full"); rr = r*Es*np.exp(-4*(y[0] - Ns))
    p_("    %-4d  %+.6e   %+.6e   %+.2e   %+.2e   %+.2e   %.5f   %.4f   %.6f   %.6f   %+.3e"
       % (n, g + d - g0 - d0, st["pa"]/st0["pa"], (st["pa"] - st0["pa"] - z[16])/abs(st["pa"]), (st["pa"] + st["pn"])/abs(st["pa"]), (st["pt"] + st["pn"])/abs(st["pa"]), st["x"], st["Delta"], np.hypot(y[5], y[6]), rr/(rr + L + V), V/rr))
open("dogrula73_cikti.txt", "w").write("\n".join(out) + "\n")
