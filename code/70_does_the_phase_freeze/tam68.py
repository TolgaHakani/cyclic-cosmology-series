# Paper 68: the small-instanton transition model of Paper 66 with a dynamical dilaton.
#   K = -ln[S + Sbar - q (Z + Zbar)^2] + |psi|^2,   W = lam Z^2 psi^2 + A psi^p exp(-tau Z) + B exp(-aS S),
#   S = s + i sigma (dilaton, its axion; alpha = aS sigma), Z = x + i u (five-brane modulus), psi = pr + i pi (transition modulus).
#   full:   V = e^K (K^{I Jbar} D_I W conj(D_J W) - 3 |W|^2)          (N = 1 supergravity, M_P = 1)
#   rigid:  V = K^{I Jbar} W_I conj(W_J)                               (curved metric, no Planck-suppressed terms)
# Kinetic term  L = (Delta'/2)^2/Delta^2 + (sigma' - 4 q x u')^2/Delta^2 + (2q/Delta)(x'^2 + u'^2) + |psi'|^2,  Delta = 2 s - 4 q x^2,
# 3 H^2 = L + V.  Benchmark normalisation: Delta_i = 1, q = 1/2 (Z canonical at the start), aS = 6 (f_alpha^2 = 2/(aS Delta)^2 = 1/18).
# Charges: P_sigma = 2 a^3 (sigma' - 4 q x u')/Delta^2,  P_u = 4 q a^3 u'/Delta - 4 q x P_sigma;  P' = -a^3 dV/d(.)
import sympy as sp, numpy as np, sys
from scipy.integrate import solve_ivp
TAU, P = 400.0, 4; A = 1/(200*np.exp(4)); D0 = 1.0; QQ = D0/2; AS = 6/D0
s, sg, x, u, pr, pi_, B, LAM = sp.symbols("s sigma x u pr pi B lam", real=True)
Sc, Zc, pc, Sb, Zb, pb = sp.symbols("S Z psi Sb Zb psib")
Kf = -sp.log(Sc + Sb - QQ*(Zc + Zb)**2) + pc*pb
Wh = lambda Z_, p_, S_: LAM*Z_**2*p_**2 + A*p_**P*sp.exp(-TAU*Z_) + B*sp.exp(-AS*S_)
Wf, Wbar = Wh(Zc, pc, Sc), Wh(Zb, pb, Sb); F = [Sc, Zc, pc]; Fb = [Sb, Zb, pb]
Kinv = sp.Matrix(3, 3, lambda i, j: sp.diff(Kf, F[i], Fb[j])).inv()
DW = [sp.diff(Wf, F[i]) + sp.diff(Kf, F[i])*Wf for i in range(3)]; DWb = [sp.diff(Wbar, Fb[i]) + sp.diff(Kf, Fb[i])*Wbar for i in range(3)]
Vfull = sp.exp(Kf)*(sum(Kinv[i, j]*DW[i]*DWb[j] for i in range(3) for j in range(3)) - 3*Wf*Wbar)
Vrig = sum(Kinv[i, j]*sp.diff(Wf, F[i])*sp.diff(Wbar, Fb[j]) for i in range(3) for j in range(3))
sub = {Sc: s + sp.I*sg, Sb: s - sp.I*sg, Zc: x + sp.I*u, Zb: x - sp.I*u, pc: pr + sp.I*pi_, pb: pr - sp.I*pi_}
q = [s, sg, x, u, pr, pi_]; par = [B, LAM]
_V = {}; _dV = {}
for name, Vc in (("full", Vfull), ("rigid", Vrig)):
    _V[name] = sp.lambdify(q + par, Vc.subs(sub), "numpy", cse=True)
    _dV[name] = sp.lambdify(q + par, [sp.diff(Vc, f).subs(sub) for f in F], "numpy", cse=True)       # holomorphic derivatives
def V(qv, Bv=0.0, lam=1.0, pot="full"): return float(np.real(_V[pot](*qv, Bv, lam)))
def gradV(qv, Bv=0.0, lam=1.0, pot="full"):
    g = []
    for z in _dV[pot](*qv, Bv, lam): g += [2*np.real(z), -2*np.imag(z)]                              # d/dRe = 2 Re, d/dIm = -2 Im
    return np.array(g, float)
Dl = 2*s - 4*QQ*x**2; Ls = sp.symbols("sd sgd xd ud prd pid", real=True)
Lk = ((2*Ls[0] - 8*QQ*x*Ls[2])/2)**2/Dl**2 + (Ls[1] - 4*QQ*x*Ls[3])**2/Dl**2 + (2*QQ/Dl)*(Ls[2]**2 + Ls[3]**2) + Ls[4]**2 + Ls[5]**2
G = sp.Matrix(6, 6, lambda i, j: sp.Rational(1, 2)*sp.diff(Lk, Ls[i], Ls[j])); Gi = G.inv()
acc = [sum(sum(Gi[a, d]*(sp.diff(G[d, b], q[c]) + sp.diff(G[d, c], q[b]) - sp.diff(G[b, c], q[d])) for d in range(6))/2*Ls[b]*Ls[c] for b in range(6) for c in range(6)) for a in range(6)]
accf = sp.lambdify(q + list(Ls), acc, "numpy", cse=True); Gf = sp.lambdify(q, G, "numpy"); Gif = sp.lambdify(q, Gi, "numpy"); Lkf = sp.lambdify(q + list(Ls), Lk, "numpy")
# state: ln a, q(6), q'(6), int x du, int (aS/2) Delta^2 P_sigma/a^3 dt, rho integrated from rho' = -6 H L
def rhs(t, y, Bv, lam, pot):
    qv, qd = y[1:7], y[7:13]; L = Lkf(*qv, *qd); H = np.sqrt((L + V(qv, Bv, lam, pot))/3)
    qdd = -np.array(accf(*qv, *qd), float) - 3*H*qd - 0.5*np.array(Gif(*qv), float) @ gradV(qv, Bv, lam, pot)
    D = 2*qv[0] - 4*QQ*qv[2]**2
    return np.concatenate([[H], qd, qdd, [qv[2]*qd[3], AS*(qd[1] - 4*QQ*qv[2]*qd[3]), -6*H*L]])
def charges(y):
    p = 2*np.exp(3*y[0])*(np.array(Gf(*y[1:7]), float) @ y[7:13]); return p[1], p[3]                # P_sigma, P_u
def delta(y): return 2*y[1] - 4*QQ*y[3]**2
def run(Bv=0.0, lam=1.0, pot="full", T=6e3, al0=0.0, psig=0.0, rtol=1e-12, init=None):
    """Initial data of Paper 66 for Z and psi (or init = (x, u, Re psi, Im psi, x', u', Re psi', Im psi')); Delta = D0, Delta' = 0, P_sigma = psig."""
    x0, u0, p10, p20, xd0, ud0, p1d, p2d = init if init is not None else (7.4e-2, -4e-3, 0.0, 3e-3, -3.9e-7, -5.7e-7, 7.9e-6, -6.2e-6); s0 = D0/2 + 2*QQ*x0**2
    sgd0 = 4*QQ*x0*ud0 + psig*D0**2/2; q0 = [s0, al0/AS, x0, u0, p10, p20]; qd0 = [4*QQ*x0*xd0, sgd0, xd0, ud0, p1d, p2d]
    y0 = [0.0] + q0 + qd0 + [0.0, 0.0, Lkf(*q0, *qd0) + V(q0, Bv, lam, pot)]
    ev = lambda t, y: y[3]; ev.direction = -1
    return solve_ivp(lambda t, y: rhs(t, y, Bv, lam, pot), [0, T], y0, method="DOP853", rtol=rtol, atol=1e-20, events=ev, dense_output=True)
def constraint(y, Bv, lam, pot):
    """relative difference between L + V and the separately integrated energy density"""
    E = Lkf(*y[1:7], *y[7:13]) + V(y[1:7], Bv, lam, pot); return (E - y[15])/E
if __name__ == "__main__":
    out = []
    def p_(s_=""):
        print(s_); out.append(s_); sys.stdout.flush()
    q0 = [0.5 + 2*QQ*0.074**2, 0.0, 0.074, -0.004, 0.0, 0.003]
    p_("V at the initial point (B = 0): full %.9e, rigid %.9e, Paper 66 (flat metric) 1.087613712e-09" % (V(q0), V(q0, pot="rigid")))
    p_("Downward crossings of x = 0, B = 0 (Paper 66 without dilaton: 3624.6255, 11170.868, 20819.890)")
    p_("  potential   t_c           a        Delta        alpha - alpha_i   4 aS q int x du   difference   P_sigma     P_u/tau       energy check")
    for pot in ("rigid", "full"):
        sol = run(pot=pot, T=4e4)
        for tc in sol.t_events[0][:3]:
            y = sol.sol(tc); Ps, Pu = charges(y)
            p_("  %-6s   %12.5f  %.5f  %.8f  %+.9e  %+.9e  %+.1e   %+.1e  %+.4e   %+.1e" % (pot, tc, np.exp(y[0]), delta(y), AS*y[2], 4*AS*QQ*y[13], AS*y[2] - 4*AS*QQ*y[13], Ps, Pu/TAU, constraint(y, 0.0, 1.0, pot)))
    p_("B = 1e-7, alpha_i = pi/2, first crossing (comparison point of the independent calculation)")
    p_("  potential   t_c           Delta        total            geometric        momentum part     P_sigma           energy check")
    for pot in ("rigid", "full"):
        sol = run(1e-7, pot=pot, al0=np.pi/2); tc = sol.t_events[0][0]; y = sol.sol(tc)
        p_("  %-6s   %12.5f  %.8f  %.9e  %.9e  %.6e   %.7e   %+.1e" % (pot, tc, delta(y), AS*y[2] - np.pi/2, 4*AS*QQ*y[13], y[14], charges(y)[0], constraint(y, 1e-7, 1.0, pot)))
    open(__file__.replace(".py", "_cikti.txt"), "w").write("\n".join(out) + "\n")
