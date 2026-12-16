# Paper 66 (working): the small-instanton transition model of Borisov, Buchbinder and Ovrut (JHEP 12 (2005) 023),
#   W = lam phi^2 psi^2 + A psi^p exp(-tau phi),  K = |phi|^2 + |psi|^2,  V = |W_phi|^2 + |W_psi|^2,
#   lam = 1, tau = 400, p = 4, A = 1/(200 e^4),
# phi = x + i u (x: distance of the five-brane from the boundary, u: its axion), psi = transition modulus,
# with the initial data of their Eqs. (4), (5) in a flat FRW background (M_P = 1, 3H^2 = |phi'|^2 + |psi'|^2 + V),
# plus a probe axion alpha, (1/2) f^2 alpha'^2, coupled only through eps F(x) cos(alpha - tau u), F = max(x, 0)/x_0.
# Question: the joint shift alpha -> alpha + c, u -> u + c/tau is a symmetry of the coupling. Is its charge
#   Q = a^3 [f^2 alpha' + 2 u'/tau]
# conserved through the transition, and what velocity is the axion left with?  dQ/dt = -(a^3/tau) dV/du.
import numpy as np, sys
from scipy.integrate import solve_ivp
out = []
def p_(s=""):
    print(s); out.append(s); sys.stdout.flush()
LAM, TAU, P = 1.0, 400.0, 4; A = 1/(200*np.exp(4)); F2 = 1/18.0; X0 = 7.4e-2
def grads(phi, psi):
    E = A*np.exp(-TAU*phi)
    Wf = 2*LAM*phi*psi**2 - TAU*psi**P*E; Wp = 2*LAM*phi**2*psi + P*psi**(P-1)*E
    Wff = 2*LAM*psi**2 + TAU**2*psi**P*E; Wfp = 4*LAM*phi*psi - TAU*P*psi**(P-1)*E; Wpp = 2*LAM*phi**2 + P*(P-1)*psi**(P-2)*E
    V = abs(Wf)**2 + abs(Wp)**2
    return V, Wf*np.conj(Wff) + Wp*np.conj(Wfp), Wf*np.conj(Wfp) + Wp*np.conj(Wpp)      # V, dV/d(phi bar), dV/d(psi bar)
def rhs(t, s, eps):
    lna, x, u, pr, pi, al, xd, ud, prd, pid, ald = s; phi = x + 1j*u; psi = pr + 1j*pi
    V, gf, gp = grads(phi, psi); Fx = max(x, 0.0)/X0; D = al - TAU*u; Vc = eps*Fx*np.cos(D)
    H = np.sqrt((xd*xd + ud*ud + prd*prd + pid*pid + 0.5*F2*ald*ald + V + Vc)/3)
    dVx = eps*np.cos(D)/X0 if x > 0 else 0.0
    # L = x'^2 + u'^2 + ... - V: 2 x'' + 6 H x' + dV/dx = 0, and dV/dx = 2 Re(dV/d phibar), dV/du = 2 Im(dV/d phibar)
    return [H, xd, ud, prd, pid, ald,
            -3*H*xd - gf.real - 0.5*dVx, -3*H*ud - gf.imag - 0.5*eps*Fx*np.sin(D)*TAU,
            -3*H*prd - gp.real, -3*H*pid - gp.imag, -3*H*ald + eps*Fx*np.sin(D)/F2]
def run(eps, al0, T=3e7):
    s0 = [0.0, 7.4e-2, -4e-3, 0.0, 3e-3, al0, -3.9e-7, -5.7e-7, 7.9e-6, -6.2e-6, 0.0]
    return solve_ivp(lambda t, s: rhs(t, s, eps), [0, T], s0, method="DOP853", rtol=1e-10, atol=1e-16, dense_output=True)
if __name__ == "__main__":
    sol = run(0.0, 0.0); ts = np.concatenate([[0], np.logspace(3, np.log10(sol.t[-1]), 25)])
    p_("BBO model with gravity, no axion coupling: t, a, Re phi, Im phi, Re psi, Im psi, V, Q_u = 2 a^3 u'/tau")
    for t in ts:
        s = sol.sol(t); V = grads(s[1] + 1j*s[2], s[3] + 1j*s[4])[0]
        p_("  t = %.3e  a = %9.4f  x = %+.5f  u = %+.3e  Re psi = %+.4f  Im psi = %+.4f  V = %.3e  Q_u = %+.3e" % (t, np.exp(s[0]), s[1], s[2], s[3], s[4], V, 2*np.exp(3*s[0])*s[7]/TAU))
    p_("expected minimum: x = -4/tau = %.4f, u = 0, |psi| = %.4f" % (-4/TAU, abs((-2*LAM*P/(TAU**2*A*np.exp(P)))**(1/(P-2)+0j))))
    open(__file__.replace(".py", "_cikti.txt"), "w").write("\n".join(out) + "\n")
