# Paper 69, stage C: the polynomial term lam Z^2 psi^2 breaks both shift symmetries. Same initial data as stage B (Theta_i = pi,
# nu'_i = 1e-8), full potential, B = 1e-7, lam = 0 against lam = 1 and intermediate values. Recorded at the end of the run
# (first crossing of x = 0, or t = T): the two charges relative to their initial value and the dilaton-axion momentum.
import numpy as np, sys, tam68 as m
from scipy.integrate import solve_ivp
out = []
def p_(s=""):
    print(s); out.append(s); sys.stdout.flush()
Bv = 1e-7
def ch(y):
    a3 = np.exp(3*y[0]); P = 2*a3*(np.array(m.Gf(*y[1:7]), float) @ y[7:13]); pr, pi_ = y[5:7]
    pa, pn, pt = P[1]/m.AS, P[3]/m.TAU, (pr*P[5] - pi_*P[4])/m.P
    return pa + pn, pt + pn, pa, pn, pt
def run(rho, xd, lam, nud=1e-8, T=2e4):
    ev = lambda t, y: y[3]; ev.direction = -1; ev.terminal = True
    q0 = [0.5 + 2*m.QQ*25e-6, np.pi/m.AS, 5e-3, 0.0, rho, 0.0]; ud = nud/m.TAU; qd0 = [4*m.QQ*5e-3*xd, 4*m.QQ*5e-3*ud, xd, ud, 0.0, 0.0]
    y0 = [0.0] + q0 + qd0 + [0.0, 0.0, m.Lkf(*q0, *qd0) + m.V(q0, Bv, lam, "full")]
    return solve_ivp(lambda t, y: m.rhs(t, y, Bv, lam, "full"), [0, T], y0, method="DOP853", rtol=1e-12, atol=1e-22, events=ev)
p_("Stage C: symmetry breaking by lam Z^2 psi^2 (full potential, B = 1e-7, Theta_i = pi, nu'_i = 1e-8, x_i = 0.005); Q0 = initial charge")
p_("  rho_i   x'_i     lam     end  t_end      |psi|_end    Q_A/Q0         Q_B/Q0         p_alpha/Q0     p_nu/Q0        p_theta/Q0")
for rho in (0.1, 0.01, 0.003):
    for xd in (-5e-6, -1e-6):
        for lam in (0.0, 1e-4, 1e-2, 1.0):
            s = run(rho, xd, lam); c0, c1 = ch(s.y[:, 0]), ch(s.y[:, -1]); Q0 = c0[0]
            p_("  %-6g  %-7g  %-6g  %s   %9.2f  %.6f   %+.6e  %+.6e  %+.6e  %+.6e  %+.6e" % (rho, xd, lam, "c" if len(s.t_events[0]) else "T", s.t[-1],
               np.hypot(*s.y[5:7, -1]), c1[0]/Q0, c1[1]/Q0, c1[2]/Q0, c1[3]/Q0, c1[4]/Q0))
open(__file__.replace(".py", "_cikti.txt"), "w").write("\n".join(out) + "\n")
