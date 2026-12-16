# Paper 66: charge budget in the transition model of Borisov, Buchbinder and Ovrut (see gecis66.py).
# 1. Q_u = 2 a^3 u'/tau against the time integral of its source -(a^3/tau) dV/du, for the full potential, for A = 0
#    (polynomial term only) and for lam = 0 (exponential term only, where V does not depend on u).
# 2. The low path from the origin to the isolated minimum: on phi = -x, psi = i y, the curve W_phi = 0 is
#    y^2 = x exp(4 - 400 x) and V = 4 x^3 (x - 0.01)^2 exp(4 - 400 x) on it.
# 3. A probe axion with eps F(x) cos(alpha - tau u), F = max(x,0)/x_0, switched off for good at the first crossing
#    x = 0: budgets Q_alpha = a^3 f^2 alpha', Q_u and their sum at the crossing, for several eps and alpha_0.
# 4. Scale factor at t = 8e5 with A = 0 for several normalisations (the source paper does not write its equations).
import numpy as np, sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from scipy.integrate import solve_ivp
import gecis66 as g
out = []
def p_(s=""):
    print(s); out.append(s); sys.stdout.flush()
def rhs(t, s, eps, on, kin=1.0, grav=1.0/3):
    # kin = 1: L = |phi'|^2 + ...; kin = 0.5: L = (1/2)|phi'|^2 + ...;  H^2 = grav * rho
    lna, x, u, pr, pi, al, xd, ud, prd, pid, ald, S = s; phi = x + 1j*u; psi = pr + 1j*pi
    V, gf, gp = g.grads(phi, psi); Fx = (max(x, 0.0)/g.X0) if on else 0.0; D = al - g.TAU*u
    rho = kin*(xd*xd + ud*ud + prd*prd + pid*pid) + 0.5*g.F2*ald*ald + V + eps*Fx*np.cos(D); H = np.sqrt(grav*rho)
    c = 1.0/kin
    return [H, xd, ud, prd, pid, ald,
            -3*H*xd - c*gf.real - 0.5*c*(eps*np.cos(D)/g.X0 if (on and x > 0) else 0.0), -3*H*ud - c*gf.imag - 0.5*c*eps*Fx*np.sin(D)*g.TAU,
            -3*H*prd - c*gp.real, -3*H*pid - c*gp.imag, -3*H*ald + eps*Fx*np.sin(D)/g.F2, -np.exp(3*lna)*2*gf.imag/g.TAU]
S0 = [0.0, 7.4e-2, -4e-3, 0.0, 3e-3, 0.0, -3.9e-7, -5.7e-7, 7.9e-6, -6.2e-6, 0.0, 0.0]
KW = dict(method="DOP853", rtol=1e-11, atol=1e-18)
def Qu(s): return 2*np.exp(3*s[0])*s[7]/g.TAU
def Qa(s): return np.exp(3*s[0])*g.F2*s[10]
cross = lambda t, s: s[1]; cross.terminal = True; cross.direction = -1
def chk(sol):
    if not (sol.success and len(sol.t_events[0]) == 1): raise RuntimeError('the first crossing x = 0 was not reached')
if __name__ == "__main__":
    A0, L0 = g.A, g.LAM
    p_("1. Charge of the five-brane axion against the integral of its source (no axion coupling)")
    p_("   case              t_end          Q_u(0)          Q_u(t_end)       Q_u - Q_u(0)      integral of source   difference")
    for name, A, L in (("full", A0, L0), ("A = 0", 0.0, L0), ("lam = 0", A0, 0.0)):
        g.A, g.LAM = A, L
        if L == 0:   # the brane does not reach x = 0 on the same time scale without the polynomial force; integrate a fixed time
            sol = solve_ivp(lambda t, s: rhs(t, s, 0.0, False), [0, 3624.6], S0, **KW); s = sol.y[:, -1]; tc = sol.t[-1]
        else:
            sol = solve_ivp(lambda t, s: rhs(t, s, 0.0, False), [0, 1e5], S0, events=cross, **KW); s = sol.y[:, -1]; tc = sol.t[-1]; chk(sol)
        p_("   %-8s   %14.6f   %+.6e   %+.6e   %+.8e   %+.8e   %.1e" % (name, tc, Qu(S0), Qu(s), Qu(s)-Qu(S0), s[11], abs(Qu(s)-Qu(S0)-s[11])))
    g.A, g.LAM = A0, L0
    p_("   analytic source for A = 0: dQ/dt = -(8 lam^2 a^3/tau) u |psi|^2 (2|phi|^2 + |psi|^2); for lam = 0 the potential does not depend on u")
    p_()
    p_("2. Low path from the origin to the minimum (phi = -x, psi = i y)")
    V = lambda x, y: g.grads(-x + 0j, 1j*y)[0]
    xs = np.linspace(0.025, 0.01, 20001); yc = np.sqrt(xs*np.exp(4 - 400*xs)); Vc = np.array([V(a, b) for a, b in zip(xs, yc)])
    p_("   curve W_phi = 0: max |V - 4x^3(x-0.01)^2 e^(4-400x)| / max V = %.1e;  y at x = 0.025: %.6f" % (abs(Vc - 4*xs**3*(xs-0.01)**2*np.exp(4-400*xs)).max()/Vc.max(), yc[0]))
    ys = np.linspace(0, yc[0], 20001); V2 = np.array([V(0.025, b) for b in ys]); st = np.linspace(0, 1, 20001); Vs = np.array([V(0.01*a, 0.1*a) for a in st])
    E0 = sum(v*v for v in S0[6:10]) + g.grads(S0[1] + 1j*S0[2], S0[3] + 1j*S0[4])[0]
    p_("   highest potential: straight path %.5e; segment x = 0.025, y: 0 -> %.6f: %.4e; segment along the curve: %.4e; initial energy density %.9e" % (Vs.max(), yc[0], V2.max(), Vc.max(), E0))
    p_("   ratio of the highest point of the low path to the initial energy: %.4f" % (max(V2.max(), Vc.max())/E0))
    p_()
    p_("3. Probe axion, coupling switched off at the first crossing: budgets at the crossing")
    p_("   eps        alpha_0/pi   t_cross      Q_alpha          Q_u              Q_alpha + Q_u     its change        source integral    difference")
    for eps in (0.0, 1e-13, 1e-12, 1e-11, 1e-10):
        for a0 in (0.0, 0.5, 1.0):
            s0 = list(S0); s0[5] = a0*np.pi
            sol = solve_ivp(lambda t, s: rhs(t, s, eps, True), [0, 1e5], s0, events=cross, **KW); s = sol.y[:, -1]; chk(sol)
            dQ = Qa(s) + Qu(s) - Qu(s0)
            p_("   %-8g   %.1f          %.3f   %+.6e   %+.6e   %+.6e   %+.6e   %+.6e   %.1e" % (eps, a0, sol.t[-1], Qa(s), Qu(s), Qa(s)+Qu(s), dQ, s[11], abs(dQ - s[11])))
            if eps == 0: break
    p_("   after the crossing the axion feels no force in this prescription: a^3 f^2 alpha' stays at Q_alpha (velocity continuous)")
    p_()
    p_("5. Vanishing initial joint charge (u'_0 = 0, alpha'_0 = 0, other data unchanged): budgets at the first crossing")
    p_("   eps        t_cross      Q(0)   Q_alpha          Q_u              Q_alpha + Q_u     source integral    difference")
    for eps in (0.0, 1e-12):
        s0 = list(S0); s0[7] = 0.0
        sol = solve_ivp(lambda t, s: rhs(t, s, eps, True), [0, 1e5], s0, events=cross, **KW); s = sol.y[:, -1]; chk(sol)
        p_("   %-8g   %.3f   %g      %+.6e   %+.6e   %+.6e   %+.6e   %.1e" % (eps, sol.t[-1], Qu(s0), Qa(s), Qu(s), Qa(s)+Qu(s), s[11], abs(Qa(s)+Qu(s)-s[11])))
    p_()
    p_("6. Coupling left on, F = max(x,0)/x_0 at all times (alpha_0 = 0): Q_alpha at the first and at the third crossing of x = 0")
    p_("   eps        t_1          t_2          t_3          Q_alpha(t_1)     Q_alpha(t_2)     Q_alpha(t_3)     change 1 -> 3")
    ev = lambda t, s: s[1]
    for eps in (1e-13, 1e-12, 1e-11):
        sol = solve_ivp(lambda t, s: rhs(t, s, eps, True), [0, 3e4], S0, events=ev, dense_output=True, **KW); te = sol.t_events[0]
        if not (sol.success and len(te) >= 3): raise RuntimeError("fewer than three crossings")
        q = [Qa(sol.sol(t)) for t in te[:3]]
        p_("   %-8g   %.3f   %.3f   %.3f   %+.5e   %+.5e   %+.5e   %+.1f %%" % (eps, te[0], te[1], te[2], q[0], q[1], q[2], 100*(q[2]/q[0]-1)))
    p_()
    p_("4. Scale factor at t = 8e5 with A = 0 for several normalisations")
    g.A = 0.0
    for name, kin, grav in (("L = |phi'|^2, H^2 = rho/3", 1.0, 1/3), ("L = (1/2)|phi'|^2, H^2 = rho/3", 0.5, 1/3), ("L = |phi'|^2, H^2 = rho/6", 1.0, 1/6), ("L = (1/2)|phi'|^2, H^2 = rho/6", 0.5, 1/6), ("L = |phi'|^2, H^2 = rho/12", 1.0, 1/12)):
        sol = solve_ivp(lambda t, s: rhs(t, s, 0.0, False, kin, grav), [0, 8e5], S0, method="DOP853", rtol=1e-9, atol=1e-16)
        p_("   %-32s a(8e5) = %.3f" % (name, np.exp(sol.y[0, -1])))
    g.A = A0
    open(__file__.replace(".py", "_cikti.txt"), "w").write("\n".join(out) + "\n")
# 7 (added after review): a point of the full potential where the source vanishes although u != 0 and psi != 0;
# the linear-response integrals of the probe axion on the uncoupled history,
#   Q_alpha(t_cross) = eps [C_c cos(alpha_0) + C_s sin(alpha_0)] + O(eps^2),
#   C_c = -int a^3 F sin(tau u) dt,  C_s = int a^3 F cos(tau u) dt;  and the largest |psi| up to t = 3e6.
if __name__ == "__main__":
    out2 = []
    def q_(s=""):
        print(s); out2.append(s)
    phi = 0.001 + 4.26270824e-5j; psi = 0.05*np.exp(1j*np.pi/4); V, gf, gp = g.grads(phi, psi)
    q_(""); q_("7. Source at phi = 0.001 + 4.26270824e-5 i, psi = 0.05 exp(i pi/4): dV/du = %.3e (dV/dx = %.3e; polynomial term alone: %.3e)" % (2*gf.imag, 2*gf.real, 8*phi.imag*abs(psi)**2*(2*abs(phi)**2 + abs(psi)**2)))
    def rl(t, s):
        d = rhs(t, s[:12], 0.0, False); F = max(s[1], 0.0)/g.X0; a3 = np.exp(3*s[0])
        return list(d) + [-a3*F*np.sin(g.TAU*s[2]), a3*F*np.cos(g.TAU*s[2])]
    sol = solve_ivp(rl, [0, 1e5], S0 + [0.0, 0.0], events=cross, **KW); chk(sol); s = sol.y[:, -1]
    q_("   linear response: C_c = %.5f, C_s = %.5f; zero of Q_alpha at alpha_0 = %.4f rad; effective r = sqrt(2)/(tau f_alpha) = %.4f" % (s[12], s[13], np.pi/2 + np.arctan(s[13]/s[12]), np.sqrt(2)/(g.TAU*np.sqrt(g.F2))))
    sl = g.run(0.0, 0.0, T=3e6); Y = sl.sol(np.linspace(0, 3e6, 3000001)); q_("   largest |psi| for t <= 3e6 (dense output, step 1): %.7f" % np.abs(Y[3] + 1j*Y[4]).max())
    open(__file__.replace(".py", "_cikti.txt"), "a").write("\n".join(out2) + "\n")
