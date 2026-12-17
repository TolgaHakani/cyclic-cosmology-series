"""Paper 73: shared functions (surface integration, free run, closed geodesic solution)."""
import os, sys, numpy as np, tam68 as m, f70
from scipy.integrate import solve_ivp
Bv, rho_i, XS = float(os.environ.get("J73_B", "1e-7")), float(os.environ.get("J73_RHO", "0.01")), float(os.environ.get("J73_XS", "0.05"))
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
    if Ks == 0: return 0.0, x, D                                # nothing moves
    if rho_r0 > 0:
        R = rho_r0/Ks; lam = (np.arcsinh(1/np.sqrt(R)) - (0.0 if np.isinf(b) else np.arcsinh(1/(b*np.sqrt(R)))))/HK
    else:
        lam = np.log(b)/HK
    v1 = (Sd - 4*q*x*Zd)/D; v2 = np.sqrt(2*q/D)*Zd; mu = np.sqrt(abs(v1)**2 + abs(v2)**2)
    if mu == 0: T = lam                                        # limit tanh(mu lam)/mu -> lam: no motion in the (S, Z) plane
    else: T = np.tanh(mu*lam)/mu if np.isfinite(mu*lam) else 1/mu
    dZ = np.sqrt(D/(2*q))*v2*T/(1 - v1*T); dS = D*v1*T/(1 - v1*T) + 4*q*x*dZ + q*dZ*dZ
    return m.AS*dS.imag, x + dZ.real, D*(1 - (mu*T)**2)/abs(1 - v1*T)**2
