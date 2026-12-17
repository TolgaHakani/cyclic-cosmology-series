"""Paper 73, first evaluation: does a radiation era after the 'fire' give the dilaton-axion phase a final value?
Model of Paper 70 (lam = 0, zero charges). Runs from rest to the surface x = 0.05; from there a radiation fluid
rho_r = r * E_s * (A_s/A)^4 is added to the Friedmann equation (E_s: field energy density on the surface).
Tracks F(t) = alpha - alpha_i and K(t) = int C / A^3 dt after the surface.   Usage: python3 ates73.py [rho_i] [B]
"""
import sys, numpy as np, tam68 as m, f70
from scipy.integrate import solve_ivp
rho_i = float(sys.argv[1]) if len(sys.argv) > 1 else 0.01
Bv = float(sys.argv[2]) if len(sys.argv) > 2 else 1e-7
XS = 0.05
def to_surface(th):
    ev = lambda t, y: y[3] - XS; ev.direction = 1; ev.terminal = True
    q0 = [0.5 + 2*m.QQ*5e-3**2, th/m.AS, 5e-3, 0.0, rho_i, 0.0]; qd0 = [0.0]*6
    y0 = [0.0] + q0 + qd0 + [0.0, 0.0, m.V(q0, Bv, 0.0, "full")]
    s = solve_ivp(lambda t, y: m.rhs(t, y, Bv, 0.0, "full"), [0, 1e10], y0, method="DOP853", rtol=1e-11, atol=1e-22, events=ev)
    return s.t_events[0][0], s.y_events[0][0]
def after(ts, ys, r, T):
    Es = m.Lkf(*ys[1:7], *ys[7:13]) + m.V(ys[1:7], Bv, 0.0, "full"); Ns = ys[0]
    def rhs(t, z):
        y = z[:16]; qv, qd = y[1:7], y[7:13]; L = m.Lkf(*qv, *qd)
        H = np.sqrt((L + m.V(qv, Bv, 0.0, "full") + r*Es*np.exp(-4*(y[0] - Ns)))/3)
        qdd = -np.array(m.accf(*qv, *qd), float) - 3*H*qd - 0.5*np.array(m.Gif(*qv), float) @ m.gradV(qv, Bv, 0.0, "full")
        st = f70.st(y, Bv)
        return np.concatenate([[H], qd, qdd, [qv[2]*qd[3], m.AS*(qd[1] - 4*m.QQ*qv[2]*qd[3]), -6*H*L], [st["C"]/st["a3"]]])
    ts_out = ts*np.array([3, 10, 30, 100, 300, 1e3, 1e4, 1e5])
    ts_out = ts_out[ts_out <= T]
    s = solve_ivp(rhs, [ts, T], np.concatenate([ys, [0.0]]), method="DOP853", rtol=1e-11, atol=1e-24, t_eval=ts_out)
    return Es, s
out = []
def p_(s=""):
    print(s); out.append(s); sys.stdout.flush()
p_("rho_i = %g, B = %g, from rest, surface x = %.2f" % (rho_i, Bv, XS))
res = {}
for lab, th in (("0", 0.0), ("pi/2", np.pi/2)):
    ts, ys = to_surface(th); st = f70.st(ys, Bv); g, d = f70.parts(ys)
    Hs = np.sqrt((m.Lkf(*ys[1:7], *ys[7:13]) + m.V(ys[1:7], Bv, 0.0, "full"))/3)
    p_("Theta_i = %-4s: t_s = %.5e  N = %.5f  Delta = %.5f  C/A^3 = %.5e  p_alpha = %+.8e  F = %+.8e  H_s = %.5e  H_s t_s = %.4f"
       % (lab, ts, ys[0], st["Delta"], st["C"]/st["a3"], st["pa"], g + d, Hs, Hs*ts))
    res[lab] = (ts, ys)
p_("\nAfter the surface: F - F_s for Theta_i = pi/2 (direct integration) against p_alpha * K, K = int C/A^3 dt (same run)")
for r in (0.0, 1.0, 10.0, 100.0, 1000.0):
    ts, ys = res["pi/2"]; g0, d0 = f70.parts(ys); pa = f70.st(ys, Bv)["pa"]
    Es, s = after(ts, ys, r, ts*1e5)
    p_("  r = %-6g  estimate p_alpha C_s/(A_s^3 H_s sqrt(1+r)) = %.5e" % (r, pa*f70.st(ys, Bv)["C"]/f70.st(ys, Bv)["a3"]/np.sqrt(Es*(1 + r)/3)))
    for k in range(s.t.size):
        y = s.y[:16, k]; g, d = f70.parts(y); stt = f70.st(y, Bv)
        p_("     t/t_s = %-7g  N - N_s = %7.4f  x = %.5f  Delta = %9.4f  p_alpha/p_s = %.8f  F - F_s = %+.6e  p_s*K = %+.6e"
           % (s.t[k]/ts, y[0] - ys[0], stt["x"], stt["Delta"], stt["pa"]/pa, g + d - g0 - d0, pa*s.y[16, k]))
open(__file__.replace(".py", "_%g_B%g_cikti.txt" % (rho_i, Bv)), "w").write("\n".join(out) + "\n")
