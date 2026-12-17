"""Paper 73, check: long evolution after the surface with radiation (r given); does p_alpha stay frozen?
Usage: python3 uzun73.py [r]"""
import sys, numpy as np, tam68 as m, f70
from scipy.integrate import solve_ivp
r = float(sys.argv[1]) if len(sys.argv) > 1 else 1000.0
Bv, rho_i, XS = 1e-7, 0.01, 0.05
ev = lambda t, y: y[3] - XS; ev.direction = 1; ev.terminal = True
q0 = [0.5 + 2*m.QQ*5e-3**2, (np.pi/2)/m.AS, 5e-3, 0.0, rho_i, 0.0]
y0 = [0.0] + q0 + [0.0]*6 + [0.0, 0.0, m.V(q0, Bv, 0.0, "full")]
s = solve_ivp(lambda t, y: m.rhs(t, y, Bv, 0.0, "full"), [0, 1e10], y0, method="DOP853", rtol=1e-11, atol=1e-22, events=ev)
ts, ys = s.t_events[0][0], s.y_events[0][0]
Es = m.Lkf(*ys[1:7], *ys[7:13]) + m.V(ys[1:7], Bv, 0.0, "full"); Ns = ys[0]; g0, d0 = f70.parts(ys); pa0 = f70.st(ys, Bv)["pa"]
def rhs(lt, y):                                   # independent variable ln t
    t = np.exp(lt); qv, qd = y[1:7], y[7:13]; L = m.Lkf(*qv, *qd)
    V = m.V(qv, Bv, 0.0, "full"); H = np.sqrt((L + V + r*Es*np.exp(-4*(y[0] - Ns)))/3)
    qdd = -np.array(m.accf(*qv, *qd), float) - 3*H*qd - 0.5*np.array(m.Gif(*qv), float) @ m.gradV(qv, Bv, 0.0, "full")
    return t*np.concatenate([[H], qd, qdd, [qv[2]*qd[3], m.AS*(qd[1] - 4*m.QQ*qv[2]*qd[3]), -6*H*L]])
stop = lambda lt, y: y[0] - Ns - 18.0; stop.terminal = True
marks = []
for n in (4, 6, 8, 10, 12, 14, 16):
    e = (lambda nn: (lambda lt, y: y[0] - Ns - nn))(n); marks.append(e)
sol = solve_ivp(rhs, [np.log(ts), np.log(ts) + 45], ys, method="DOP853", rtol=1e-10, atol=1e-26, events=marks + [stop])
out = ["r = %g: after the surface (Theta_i = pi/2), full potential kept" % r, "   n = N - N_s   F - F_s        p_alpha/p_s      x         Delta     V/(rho_r)    rad. share"]
pts = [(n, sol.y_events[i][0]) for i, n in enumerate((4, 6, 8, 10, 12, 14, 16)) if len(sol.y_events[i])] + ([(18, sol.y_events[-1][0])] if len(sol.y_events[-1]) else [])
for n, y in pts:
    g, d = f70.parts(y); st = f70.st(y, Bv); L = m.Lkf(*y[1:7], *y[7:13]); V = m.V(y[1:7], Bv, 0.0, "full"); rr = r*Es*np.exp(-4*(y[0] - Ns))
    out.append("   %5.1f   %+.6e   %+.6e   %.5f   %.4f   %+.3e   %.6f" % (n, g + d - g0 - d0, st["pa"]/pa0, st["x"], st["Delta"], V/rr, rr/(rr + L + V)))
out.append("status: %s, steps %d" % (sol.message, sol.t.size))
print("\n".join(out)); open("uzun73_r%g_cikti.txt" % r, "w").write("\n".join(out) + "\n")
