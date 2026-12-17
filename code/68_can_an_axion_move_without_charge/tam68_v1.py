# Paper 68, first version (normalisation Delta_i = 2, q = 1, aS = 3, W_0 multiplied by sqrt(2)); superseded by tam68.py,
# kept because it shows that t_c and Delta alpha_c do not depend on this choice.
#   K = -ln[S + Sbar - q (Z + Zbar)^2] + |psi|^2,   W = sqrt(D0) [lam Z^2 psi^2 + A psi^p exp(-tau Z)] + B exp(-aS S),
#   V = e^K (K^{I Jbar} D_I W conj(D_J W) - 3 |W|^2)      (N = 1 supergravity, M_P = 1),
#   S = s + i sigma (dilaton and its axion), Z = x + i u (five-brane modulus), psi = pr + i pi (transition modulus).
# Kinetic term  L = K_{I Jbar} Phi'^I conj(Phi'^J) = (Delta'/2)^2/Delta^2 + (sigma' - 4 q x u')^2/Delta^2 + (2q/Delta)(x'^2 + u'^2) + |psi'|^2,
# Delta = 2 s - 4 q x^2;  3 H^2 = L + V.  Normalisation: 2 q/D0 = 1 (Z canonical at Delta = D0); the factor sqrt(D0) in W
# makes V equal to the potential of Paper 66 at Delta = D0 up to Planck-suppressed terms.
import sympy as sp, numpy as np, sys
from scipy.integrate import solve_ivp
LAM, TAU, P = 1.0, 400.0, 4; A = 1/(200*np.exp(4)); D0 = 2.0; QQ = D0/2; AS = 6/D0        # aS*D0 = 6: f_alpha^2 = 2/(aS^2 D0^2) = 1/18
s, sg, x, u, pr, pi_, B = sp.symbols("s sigma x u pr pi B", real=True)
S = s + sp.I*sg; Z = x + sp.I*u; psi = pr + sp.I*pi_
Sc, Zc, pc, Sb, Zb, pb = sp.symbols("S Z psi Sb Zb psib")
Kf = -sp.log(Sc + Sb - QQ*(Zc + Zb)**2) + pc*pb
Wf = sp.sqrt(D0)*(LAM*Zc**2*pc**2 + A*pc**P*sp.exp(-TAU*Zc)) + B*sp.exp(-AS*Sc)
F = [Sc, Zc, pc]; Fb = [Sb, Zb, pb]
Kmat = sp.Matrix(3, 3, lambda i, j: sp.diff(Kf, F[i], Fb[j])); Kinv = Kmat.inv()
Wbar = sp.sqrt(D0)*(LAM*Zb**2*pb**2 + A*pb**P*sp.exp(-TAU*Zb)) + B*sp.exp(-AS*Sb)
DW = [sp.diff(Wf, F[i]) + sp.diff(Kf, F[i])*Wf for i in range(3)]; DWb = [sp.diff(Wbar, Fb[i]) + sp.diff(Kf, Fb[i])*Wbar for i in range(3)]
Vc = sp.exp(Kf)*(sum(Kinv[i, j]*DW[i]*DWb[j] for i in range(3) for j in range(3)) - 3*Wf*Wbar)
sub = {Sc: S, Sb: sp.conjugate(S), Zc: Z, Zb: sp.conjugate(Z), pc: psi, pb: sp.conjugate(psi)}
q = [s, sg, x, u, pr, pi_]
Vfun = sp.lambdify(q + [B], Vc.subs(sub), "numpy", cse=True)
dVc = [sp.diff(Vc, f) for f in F]                                   # dV/dPhi^I (holomorphic derivative); dV/dRe = 2 Re, dV/dIm = -2 Im
dVfun = sp.lambdify(q + [B], [d.subs(sub) for d in dVc], "numpy", cse=True)
def V(qv, Bv=0.0): return float(np.real(Vfun(*qv, Bv)))
def gradV(qv, Bv=0.0):
    d = dVfun(*qv, Bv); g = []
    for z in d: g += [2*np.real(z), -2*np.imag(z)]
    return np.array(g, float)
# real metric G (L = G_ab q'^a q'^b) and Christoffel symbols
Dl = 2*s - 4*QQ*x**2
Ls = sp.symbols("sd sgd xd ud prd pid", real=True)
Lk = ((2*Ls[0] - 8*QQ*x*Ls[2])/2)**2/Dl**2 + (Ls[1] - 4*QQ*x*Ls[3])**2/Dl**2 + (2*QQ/Dl)*(Ls[2]**2 + Ls[3]**2) + Ls[4]**2 + Ls[5]**2
G = sp.Matrix(6, 6, lambda i, j: sp.Rational(1, 2)*sp.diff(Lk, Ls[i], Ls[j])); Gi = G.inv()
Gam = [[[sp.simplify(sum(Gi[a, d]*(sp.diff(G[d, b], q[c]) + sp.diff(G[d, c], q[b]) - sp.diff(G[b, c], q[d])) for d in range(6))/2) for c in range(6)] for b in range(6)] for a in range(6)]
acc = [sum(Gam[a][b][c]*Ls[b]*Ls[c] for b in range(6) for c in range(6)) for a in range(6)]
accf = sp.lambdify(q + list(Ls), acc, "numpy", cse=True); Gf = sp.lambdify(q, G, "numpy"); Gif = sp.lambdify(q, Gi, "numpy"); Lkf = sp.lambdify(q + list(Ls), Lk, "numpy")
def rhs(t, y, Bv):
    qv, qd = y[1:7], y[7:13]; H = np.sqrt((Lkf(*qv, *qd) + V(qv, Bv))/3)
    qdd = -np.array(accf(*qv, *qd), float) - 3*H*qd - 0.5*np.array(Gif(*qv), float) @ gradV(qv, Bv)
    return np.concatenate([[H], qd, qdd, [qv[2]*qd[3]]])                       # last: d/dt int x du
def charges(y):
    a3 = np.exp(3*y[0]); p = 2*a3*(np.array(Gf(*y[1:7]), float) @ y[7:13]); return p[1], p[3]       # P_sigma, P_u
def run(Bv=0.0, T=4e4, sig0=0.0, psig=0.0, rtol=1e-11):
    x0, u0 = 7.4e-2, -4e-3; xd0, ud0 = -3.9e-7, -5.7e-7; s0 = D0/2 + 2*QQ*x0**2; sd0 = 4*QQ*x0*xd0       # Delta = D0, Delta' = 0
    sgd0 = 4*QQ*x0*ud0 + psig*D0**2/2                                                                 # P_sigma(0) = psig
    y0 = [0.0, s0, sig0, x0, u0, 0.0, 3e-3, sd0, sgd0, xd0, ud0, 7.9e-6, -6.2e-6, 0.0]
    ev = lambda t, y: y[3]; ev.direction = -1
    return solve_ivp(lambda t, y: rhs(t, y, Bv), [0, T], y0, method="DOP853", rtol=rtol, atol=1e-18, events=ev, dense_output=True)
if __name__ == "__main__":
    out = []
    def p_(s_=""):
        print(s_); out.append(s_); sys.stdout.flush()
    import sys as _s; sys.path.insert(0, __import__("os").path.dirname(__import__("os").path.abspath(__file__))); import gecis66 as g6
    q0 = [1.0 + 2*QQ*0.074**2, 0.0, 0.074, -0.004, 0.0, 0.003]
    p_("check: V(sugra, Delta = D0, B = 0) = %.9e ; V(Paper 66) = %.9e" % (V(q0), g6.grads(0.074 - 0.004j, 0.003j)[0]))
    sol = run(0.0); tc = sol.t_events[0]
    p_("B = 0: crossings of x = 0 at t = %s   (Paper 66 without dilaton: 3624.6255, 11170.868, 20819.890)" % np.array2string(tc[:3], precision=4))
    p_("       t         a        Delta       s-s0        x          u           sigma         4q int x du     sigma - 4q int x du   P_sigma      P_u")
    for t in [0, 1000, 2000] + list(tc[:3]) + [4e4]:
        y = sol.sol(t); Ps, Pu = charges(y)
        p_("  %10.3f  %.5f  %.7f  %+.3e  %+.5f  %+.4e  %+.6e  %+.6e  %+.2e  %+.2e  %+.3e" % (t, np.exp(y[0]), 2*y[1] - 4*QQ*y[3]**2, y[1] - sol.y[1, 0], y[3], y[4], y[2], 4*QQ*y[13], y[2] - 4*QQ*y[13], Ps, Pu))
    p_("Delta alpha = aS sigma at the first crossing: %+.6e   (zeroth order, frozen dilaton: 12 * 7.642145e-5 = 9.17057e-4)" % (AS*sol.sol(tc[0])[2]))
    open(__file__.replace(".py", "_cikti.txt"), "w").write("\n".join(out) + "\n")
