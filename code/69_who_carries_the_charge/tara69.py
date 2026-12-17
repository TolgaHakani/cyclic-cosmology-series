# Paper 69, stage B: is the locked share reached in the full six-field system? (lam = 0, B = 1e-7, full supergravity potential)
# Initial data: x = 0.005, u = 0, psi = rho_i (real), alpha_i = Theta_i, Delta = 1, radial fields at rest except x' as given,
# P_sigma = 0, P_theta = 0, and a small momentum of the brane axion, nu' = 1e-8 (so Q_A = Q_B = Q).
# Each run ends at the first crossing of x = 0 or at t = 1e5. Recorded: conservation of the two charges, the actual share p_alpha/Q,
# the locked share p*/Q, eps_lock = |p_alpha - p*|/|Q|, m_Theta/H and the number of oscillations of the relative angle.
#   m_Theta^2 = Lambda_F D,  Lambda_F = 2 e^K |G| |M| (a Delta + p - 2 + rho^2 + 2 a x Delta tau),  D = 1/I_a + (1-k)^2/I_n + 1/I_t.
import numpy as np, sys, tam68 as m
out = []
def p_(s=""):
    print(s); out.append(s); sys.stdout.flush()
Bv = 1e-7
def st(y):
    a3 = np.exp(3*y[0]); P = 2*a3*(np.array(m.Gf(*y[1:7]), float) @ y[7:13]); s, sg, x, u, pr, pi_ = y[1:7]
    pa, pn, pt = P[1]/m.AS, P[3]/m.TAU, (pr*P[5] - pi_*P[4])/m.P; D_ = m.delta(y); rho2 = pr*pr + pi_*pi_
    Ia, In, It = 2/(m.AS*D_)**2, 4*m.QQ/(D_*m.TAU**2), 2*rho2/m.P**2; k = 4*m.AS*m.QQ*x/m.TAU; QA, QB = pa + pn, pt + pn
    Dn = 1/Ia + (1-k)**2/In + 1/It; ps = ((1-k)*QA/In + (QA - QB)/It)/Dn
    G = Bv*np.exp(-m.AS*s); M = m.A*rho2**(m.P/2)*np.exp(-m.TAU*x)
    Lam = 2*np.exp(rho2)/D_*G*M*(m.AS*D_ + m.P - 2 + rho2 + 2*m.AS*x*D_*m.TAU)
    H = np.sqrt((m.Lkf(*y[1:7], *y[7:13]) + m.V(y[1:7], Bv, 0.0, "full"))/3)
    return dict(QA=QA, QB=QB, pa=pa, ps=ps, x=x, rho=np.sqrt(rho2), mT=np.sqrt(max(Lam*Dn, 0.0)), H=H, Th=m.AS*sg - m.TAU*u + m.P*np.arctan2(pi_, pr))
def run(rho, xd, Th, nud, T=1e5):
    ev = lambda t, y: y[3]; ev.direction = -1; ev.terminal = True
    q0 = [0.5 + 2*m.QQ*25e-6, Th/m.AS, 5e-3, 0.0, rho, 0.0]; ud = nud/m.TAU; qd0 = [4*m.QQ*5e-3*xd, 4*m.QQ*5e-3*ud, xd, ud, 0.0, 0.0]
    y0 = [0.0] + q0 + qd0 + [0.0, 0.0, m.Lkf(*q0, *qd0) + m.V(q0, Bv, 0.0, "full")]
    from scipy.integrate import solve_ivp
    return solve_ivp(lambda t, y: m.rhs(t, y, Bv, 0.0, "full"), [0, T], y0, method="DOP853", rtol=1e-12, atol=1e-22, events=ev, dense_output=True)
p_("Stage B: lam = 0, B = 1e-7, full potential; nu'_i = 1e-8; end = first crossing of x = 0 (c) or t = 1e5 (T)")
p_("For Theta_i = pi/2 the potential produces momentum even at zero charge: there the share is the response to the charge,")
p_("[p_alpha(nu'_i) - p_alpha(0)]/Q, and p* is evaluated with the charges (it does not contain the zero-charge momentum).")
p_("  rho_i   x'_i     Theta_i  end  t_end       x_end     |psi|_end  Q_A/Q_A(0)-1  Q_B/Q_B(0)-1  m/H start  m/H end    oscillations  locked p*/Q  actual share   eps_lock")
for Th in (np.pi, np.pi/2):
    for rho in (0.1, 0.01, 0.003):
        for xd in (0.0, -1e-6, -5e-6):
            sol = run(rho, xd, Th, 1e-8); te = sol.t[-1]; kind = "c" if len(sol.t_events[0]) else "T"; s0, s1 = st(sol.y[:, 0]), st(sol.y[:, -1])
            tt = np.linspace(0, te, 6001); mm = np.array([st(sol.sol(t))["mT"] for t in tt]); nosc = np.trapezoid(mm, tt)/(2*np.pi)
            pa = s1["pa"]
            if Th != np.pi:
                c0 = run(rho, xd, Th, 0.0, T=te*(1 + 1e-12) if kind == "T" else 1e5); pa = pa - st(c0.y[:, -1])["pa"]
            Q = s1["QA"]
            p_("  %-6g  %-7g  %.4f   %s   %10.2f  %+.6f  %.6f   %+.1e      %+.1e      %8.2f   %8.2e   %9.3f     %.5f      %+.4e   %.3e" % (
                rho, xd, Th, kind, te, s1["x"], s1["rho"], s1["QA"]/s0["QA"] - 1, s1["QB"]/s0["QB"] - 1, s0["mT"]/s0["H"], s1["mT"]/s1["H"], nosc, s1["ps"]/Q, pa/Q, abs(pa - s1["ps"])/abs(Q)))
open(__file__.replace(".py", "_cikti.txt"), "w").write("\n".join(out) + "\n")
