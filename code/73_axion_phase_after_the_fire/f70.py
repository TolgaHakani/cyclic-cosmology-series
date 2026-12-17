# Paper 70: shared functions. Model of Paper 68/69 with lam = 0 (module tam68.py). State vector of tam68.rhs:
# y = [ln A, s, sigma, x, u, Re psi, Im psi, their six velocities, int x du, a int (sigma' - 4 q x u') dt, rho_int].
# The displacement of the dilaton-axion angle is exactly  F = alpha - alpha_i = 4 a q y[13] + y[14]  (geometric + direct part).
import numpy as np, tam68 as m
from scipy.integrate import solve_ivp
def run(Bv, rho, xd, th, T, nu0=0.0, vth0=0.0, x0=5e-3, event=True, rtol=1e-12):
    """Zero angular momenta; alpha_i = th, nu_i = nu0, vartheta_i = vth0 (so Theta_i = th - nu0 + vth0); Delta_i = 1, Delta'_i = 0."""
    ev = lambda t, y: y[3]; ev.direction = -1; ev.terminal = True; ph = vth0/m.P
    q0 = [0.5 + 2*m.QQ*x0**2, th/m.AS, x0, nu0/m.TAU, rho*np.cos(ph), rho*np.sin(ph)]; qd0 = [4*m.QQ*x0*xd, 0.0, xd, 0.0, 0.0, 0.0]
    y0 = [0.0] + q0 + qd0 + [0.0, 0.0, m.Lkf(*q0, *qd0) + m.V(q0, Bv, 0.0, "full")]
    return solve_ivp(lambda t, y: m.rhs(t, y, Bv, 0.0, "full"), [0, T], y0, method="DOP853", rtol=rtol, atol=1e-22, events=ev if event else None, dense_output=True)
def parts(y): return 4*m.AS*m.QQ*y[13], y[14]                       # geometric and direct parts of F
def st(y, Bv):
    a3 = np.exp(3*y[0]); P = 2*a3*(np.array(m.Gf(*y[1:7]), float) @ y[7:13]); s, sg, x, u, pr, pi_ = y[1:7]; D_ = m.delta(y); rho2 = pr*pr + pi_*pi_
    Ia, In = 2/(m.AS*D_)**2, 4*m.QQ/(D_*m.TAU**2); k = 4*m.AS*m.QQ*x/m.TAU
    Lam = 2*np.exp(rho2)/D_*Bv*np.exp(-m.AS*s)*m.A*rho2**(m.P/2)*np.exp(-m.TAU*x)*(m.AS*D_ + m.P - 2 + rho2 + 2*m.AS*x*D_*m.TAU)
    return dict(a3=a3, pa=P[1]/m.AS, pn=P[3]/m.TAU, pt=(pr*P[5] - pi_*P[4])/m.P, C=1/Ia - k*(1 - k)/In, Lam=Lam, x=x, Delta=D_, N=y[0])
def fourier(v, nmax):
    """Coefficients of v(Theta_j), Theta_j = 2 pi j/N: mean, c_n, s_n for n = 1..nmax."""
    N = v.size; th = 2*np.pi*np.arange(N)/N
    return np.mean(v), np.array([2*np.mean(v*np.cos(n*th)) for n in range(1, nmax + 1)]), np.array([2*np.mean(v*np.sin(n*th)) for n in range(1, nmax + 1)])
def jstats(v, nmax):
    """From samples of F: J(0) - 1, J(pi) - 1 and <J^2> - 1 = (1/2) sum n^2 (c_n^2 + s_n^2)."""
    _, c, s = fourier(v, nmax); n = np.arange(1, nmax + 1)
    return np.sum(n*s), np.sum(n*s*(-1.0)**n), 0.5*np.sum(n**2*(c**2 + s**2)), c, s
