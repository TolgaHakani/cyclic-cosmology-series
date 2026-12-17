# Paper 69: (a) the small transfer from a double integral of the interference potential, against the full dynamics;
# (b) Theta_i = pi/2: actual momentum, linear response to the charge (central differences) and the two errors;
# (c) lam != 0: the change of the two charges against the integrals of their sources.
# Conventions as in tara69.py (L = A^3 (L_kin - V); p_alpha = P_sigma/a, p_nu = P_u/tau, p_theta = P_arg(psi)/p).
#   (a) with Theta = pi + delta, V = V_rad + Lambda cos Theta, Q_A = Q_B = Q and p_alpha small:
#         delta' = -(Q/A^3)(1-k)/I_nu ,  p_alpha' = -A^3 Lambda delta
#         =>  p_alpha(t)/Q = int_0^t dt' A^3 Lambda  int_0^t' dt'' (1-k)/(A^3 I_nu)
#   (c)   Q_A' = -A^3 (V_sigma/a + V_u/tau),  Q_B' = -A^3 (V_theta/p + V_u/tau),  V_theta = pr V_pi - pi V_pr.
import numpy as np, sys, tam68 as m
from scipy.integrate import solve_ivp, cumulative_trapezoid, simpson
out = []
def p_(s=""):
    print(s); out.append(s); sys.stdout.flush()
Bv = 1e-7
def st(y, lam=0.0):
    a3 = np.exp(3*y[0]); P = 2*a3*(np.array(m.Gf(*y[1:7]), float) @ y[7:13]); s, sg, x, u, pr, pi_ = y[1:7]
    pa, pn, pt = P[1]/m.AS, P[3]/m.TAU, (pr*P[5] - pi_*P[4])/m.P; D_ = m.delta(y); rho2 = pr*pr + pi_*pi_
    Ia, In, It = 2/(m.AS*D_)**2, 4*m.QQ/(D_*m.TAU**2), 2*rho2/m.P**2; k = 4*m.AS*m.QQ*x/m.TAU; QA, QB = pa + pn, pt + pn
    Dn = 1/Ia + (1-k)**2/In + 1/It; ps = ((1-k)*QA/In + (QA - QB)/It)/Dn
    G = Bv*np.exp(-m.AS*s); M = m.A*rho2**(m.P/2)*np.exp(-m.TAU*x)
    Lam = 2*np.exp(rho2)/D_*G*M*(m.AS*D_ + m.P - 2 + rho2 + 2*m.AS*x*D_*m.TAU)
    return dict(QA=QA, QB=QB, pa=pa, pn=pn, pt=pt, ps=ps, a3=a3, k=k, In=In, Lam=Lam, mT2=Lam*Dn)
def run(rho, xd, Th, nud, lam=0.0, T=1e5):
    ev = lambda t, y: y[3]; ev.direction = -1; ev.terminal = True
    q0 = [0.5 + 2*m.QQ*25e-6, Th/m.AS, 5e-3, 0.0, rho, 0.0]; ud = nud/m.TAU; qd0 = [4*m.QQ*5e-3*xd, 4*m.QQ*5e-3*ud, xd, ud, 0.0, 0.0]
    y0 = [0.0] + q0 + qd0 + [0.0, 0.0, m.Lkf(*q0, *qd0) + m.V(q0, Bv, lam, "full")]
    return solve_ivp(lambda t, y: m.rhs(t, y, Bv, lam, "full"), [0, T], y0, method="DOP853", rtol=1e-12, atol=1e-22, events=ev, dense_output=True)
grid = [(r, xd) for r in (0.1, 0.01, 0.003) for xd in (0.0, -1e-6, -5e-6)]
p_("(a) Theta_i = pi, nu'_i = 1e-8: transfer to the dilaton axion, double integral (12001 points on the trajectory) against the full dynamics")
p_("  rho_i   x'_i     t_end       double integral   full p_alpha/Q    rel. diff    (1/2)(p*/Q)(m t)^2 with initial values")
for rho, xd in grid:
    s = run(rho, xd, np.pi, 1e-8); te = s.t[-1]; tt = np.linspace(0, te, 12001); S = [st(s.sol(t)) for t in tt]
    a3 = np.array([d["a3"] for d in S]); inner = cumulative_trapezoid(np.array([(1 - d["k"])/d["In"] for d in S])/a3, tt, initial=0)
    I2 = simpson(a3*np.array([d["Lam"] for d in S])*inner, x=tt); f = st(s.y[:, -1]); full = f["pa"]/f["QA"]
    p_("  %-6g  %-7g  %10.2f  %.6e      %.6e      %+.2e    %.4e" % (rho, xd, te, I2, full, I2/full - 1, 0.5*S[0]["ps"]/S[0]["QA"]*S[0]["mT2"]*te**2))
p_("")
p_("(b) Theta_i = pi/2: actual momentum p_alpha/Q at nu'_i = 1e-8 (Q its charge), response chi = [p_alpha(+Q) - p_alpha(-Q)]/2Q with nu'_i = +-1e-8 and +-5e-9,")
p_("    one-sided difference, eps_lock = |p_alpha - p*|/|Q| (actual) and eps_resp = |chi - p*/Q|")
p_("  rho_i   x'_i     end  p_alpha(+Q)/Q     p_alpha(0)/Q      one-sided      chi (1e-8)     chi (5e-9)     p*/Q       eps_lock     eps_resp")
for rho, xd in grid:
    sp_ = run(rho, xd, np.pi/2, 1e-8); te = sp_.t[-1]; cr = len(sp_.t_events[0]) > 0; T2 = 1e5
    def end(nud):
        r = run(rho, xd, np.pi/2, nud, T=T2); return st(r.y[:, -1])
    fp = st(sp_.y[:, -1]); fm, f0, hp, hm = end(-1e-8), end(0.0), end(5e-9), end(-5e-9); Q = fp["QA"]
    chi = (fp["pa"] - fm["pa"])/(2*Q); chi2 = (hp["pa"] - hm["pa"])/Q
    p_("  %-6g  %-7g  %s   %+.8e   %+.8e   %+.4e   %+.5e   %+.5e   %.5f    %.4e   %.4e" % (rho, xd, "c" if cr else "T", fp["pa"]/Q, f0["pa"]/Q,
       (fp["pa"] - f0["pa"])/Q, chi, chi2, fp["ps"]/Q, abs(fp["pa"] - fp["ps"])/abs(Q), abs(chi - fp["ps"]/Q)))
p_("")
p_("(c) lam != 0 (Theta_i = pi, nu'_i = 1e-8): change of the charges against the integrals of their sources (Simpson, 20001 points), in units of Q0")
p_("  rho_i   x'_i     lam    t_end      dQ_A/Q0         source A        diff        dQ_B/Q0         source B        diff        (Q_A-Q_B)/Q0    (p_alpha-p_theta)/Q0")
for rho, xd, lam, T in ((0.1, -5e-6, 0.01, 2e4), (0.1, -5e-6, 1.0, 2e4), (0.1, -1e-6, 0.01, 2e4), (0.01, -1e-6, 1.0, 2e4)):
    s = run(rho, xd, np.pi, 1e-8, lam=lam, T=T); te = s.t[-1]; tt = np.linspace(0, te, 20001); sa = np.empty(tt.size); sb = np.empty(tt.size)
    for i, t in enumerate(tt):
        y = s.sol(t); g = np.asarray(m.gradV(y[1:7], Bv, lam, "full"), float).ravel(); a3 = np.exp(3*y[0]); vth = y[5]*g[5] - y[6]*g[4]
        sa[i] = -a3*(g[1]/m.AS + g[3]/m.TAU); sb[i] = -a3*(vth/m.P + g[3]/m.TAU)
    c0, c1 = st(s.y[:, 0]), st(s.y[:, -1]); Q0 = c0["QA"]; dA, dB = (c1["QA"] - Q0)/Q0, (c1["QB"] - c0["QB"])/Q0; SA, SB = simpson(sa, x=tt)/Q0, simpson(sb, x=tt)/Q0
    p_("  %-6g  %-7g  %-5g  %9.2f  %+.8e  %+.8e  %+.1e    %+.8e  %+.8e  %+.1e    %+.6e   %+.6e" % (rho, xd, lam, te, dA, SA, dA - SA, dB, SB, dB - SB,
       (c1["QA"] - c1["QB"])/Q0, (c1["pa"] - c1["pt"])/Q0))
open(__file__.replace(".py", "_cikti.txt"), "w").write("\n".join(out) + "\n")
