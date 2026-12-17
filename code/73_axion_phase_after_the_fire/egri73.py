"""Paper 73, appendix: sensitivity of the reference results to a constant spatial curvature of the closed (S^3) kind.
H^2 = (K + V + rho_r)/3 - kappa/A^2 with the same kappa before and after matching and for all phases; A_i = 1.
Reference run, full potential kept, surface x_s = 0.05, complete conversion (f = 1), read at n = 8.
Usage: python3 egri73.py [kappa]
"""
import sys; KAP = float(sys.argv[1]) if len(sys.argv) > 1 else 3.76472272109533e-26; sys.argv = sys.argv[:1]
import numpy as np, tam68 as m, f70, j73
from scipy.integrate import solve_ivp
Bv, rho_i, XS, NEND = j73.Bv, j73.rho_i, j73.XS, 8.0
def run(th, kap):
    """Returns F (total displacement) at n = NEND, N_s, K_rad,s, and |Omega_K| on the surface and at n = NEND."""
    def acc(y, H):
        qv, qd = y[1:7], y[7:13]
        return -np.array(m.accf(*qv, *qd), float) - 3*H*qd - 0.5*np.array(m.Gif(*qv), float) @ m.gradV(qv, Bv, 0.0, "full")
    def rhs1(t, y):
        qv, qd = y[1:7], y[7:13]; L = m.Lkf(*qv, *qd); H = np.sqrt((L + m.V(qv, Bv, 0.0, "full"))/3 - kap*np.exp(-2*y[0]))
        return np.concatenate([[H], qd, acc(y, H), [qv[2]*qd[3], m.AS*(qd[1] - 4*m.QQ*qv[2]*qd[3]), -6*H*L]])
    ev = lambda t, y: y[3] - XS; ev.direction = 1; ev.terminal = True
    q0 = [0.5 + 2*m.QQ*5e-3**2, th/m.AS, 5e-3, 0.0, rho_i, 0.0]; y0 = [0.0] + q0 + [0.0]*6 + [0.0, 0.0, m.V(q0, Bv, 0.0, "full")]
    s = solve_ivp(rhs1, [0, 1e10], y0, method="DOP853", rtol=1e-12, atol=1e-24, events=ev)
    assert s.status == 1 and len(s.t_events[0]) == 1, "surface not reached"
    ts, ys = s.t_events[0][0], s.y_events[0][0]; Ns = ys[0]; y2, rr0 = j73.matched(ys, 1.0)
    Hs2 = (m.Lkf(*ys[1:7], *ys[7:13]) + m.V(ys[1:7], Bv, 0.0, "full"))/3 - kap*np.exp(-2*Ns)
    def H2(y): return (m.Lkf(*y[1:7], *y[7:13]) + m.V(y[1:7], Bv, 0.0, "full") + rr0*np.exp(-4*(y[0] - Ns)))/3 - kap*np.exp(-2*y[0])
    def rhs2(lt, y):
        t = np.exp(lt); qv, qd = y[1:7], y[7:13]; H = np.sqrt(H2(y))
        return t*np.concatenate([[H], qd, acc(y, H), [qv[2]*qd[3], m.AS*(qd[1] - 4*m.QQ*qv[2]*qd[3]), -6*H*m.Lkf(*qv, *qd)]])
    e2 = lambda lt, y: y[0] - Ns - NEND; e2.terminal = True
    s2 = solve_ivp(rhs2, [np.log(ts), np.log(ts) + 60], y2, method="DOP853", rtol=1e-10, atol=1e-26, events=e2)
    assert s2.status == 1 and len(s2.t_events[0]) == 1, "n = 8 not reached"
    y = s2.y_events[0][0]; g, d = f70.parts(y)
    return g + d, Ns, rr0, kap*np.exp(-2*Ns)/Hs2, kap*np.exp(-2*y[0])/H2(y)
out = ["Paper 73, curvature sensitivity: rho_i = %g, B = %g, x_s = %g, f = 1, full potential, n = %g, kappa = %.14e" % (rho_i, Bv, XS, NEND, KAP),
       "    case     F(pi/2) at n = 8      |Omega_K| on the surface   |Omega_K| at n = 8    N_s(pi/2)"]
res = {}
for name, kap in (("flat", 0.0), ("closed", KAP)):
    F, Ns, rr, o1, o2 = run(np.pi/2, kap); res[name] = F
    out.append("    %-7s  %.13f     %.6e               %.6e          %.10f" % (name, F, o1, o2, Ns))
out.append("    closed - flat: %+.6e" % (res["closed"] - res["flat"]))
out.append("    case     h        J(0) - 1          J(pi) - 1         N_rad'(pi/2)")
for name, kap in (("flat", 0.0), ("closed", KAP)):
    for h in (2e-4, 1e-4):
        row = []
        for th0 in (0.0, np.pi):
            a, b = run(th0 + h, kap), run(th0 - h, kap); row.append((a[0] - b[0])/(2*h))
        a, b = run(np.pi/2 + h, kap), run(np.pi/2 - h, kap); nr = ((a[1] + 0.25*np.log(a[2])) - (b[1] + 0.25*np.log(b[2])))/(2*h)
        out.append("    %-7s  %.0e   %+.11f   %+.11f   %+.10f" % (name, h, row[0], row[1], nr))
print("\n".join(out)); open("egri73_cikti.txt", "w").write("\n".join(out) + "\n")
