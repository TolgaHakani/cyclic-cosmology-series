# Shared functions of aktarim69.py and uzun69.py (state and run)
import numpy as np, sys, tam68 as m
from scipy.integrate import solve_ivp, cumulative_trapezoid, simpson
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
