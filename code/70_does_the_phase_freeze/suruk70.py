# Paper 70, part 3: the drift after the momentum has frozen.
# (a) exact identity at zero charges: F(t) = int_0^t C p_alpha/A^3 dt', C = 1/I_alpha - k(1-k)/I_nu (run rho_i = 0.01, Theta_i = pi/2);
# (b) frozen-momentum form F(t) = F(t_d) + p_alpha,d K(t), K = int_{t_d}^t C/A^3 dt', with t_d = 5e7;
# (c) zero of C on the trajectory of the rho_i = 0.1 run; (d) linearity in B at the surface x = 0.05 for rho_i = 0.1 (16 phases, B = 1e-8 against 1e-7), and the B dependence of the radial
#     background from rest for rho_i = 0.01.
import numpy as np, sys, tam68 as m, f70 as f
from scipy.integrate import simpson
from scipy.optimize import brentq
out = []
def p_(s=""):
    print(s); out.append(s); sys.stdout.flush()
B = 1e-7; s = f.run(B, 0.01, 0.0, np.pi/2, 2.2e8, event=False, rtol=1e-11)
def integ(t0, t1, fn, n=40001):
    tt = np.geomspace(max(t0, 1.0), t1, n) if t0 == 0 else np.linspace(t0, t1, n); return simpson(np.array([fn(t) for t in tt]), x=tt) + (fn(0.5)*1.0 if t0 == 0 else 0.0)
g = lambda t: (lambda d: d["C"]*d["pa"]/d["a3"])(f.st(s.sol(t), B)); kf = lambda t: (lambda d: d["C"]/d["a3"])(f.st(s.sol(t), B))
p_("(a), (b)  rho_i = 0.01, from rest, Theta_i = pi/2, B = 1e-7")
p_("  t        x          p_alpha            F (integrated with the fields)   int C p_alpha/A^3     rel. diff    F(t_d) + p_alpha,d K(t), t_d = 5e7   rel. diff")
yd = s.sol(5e7); Fd = sum(f.parts(yd)); pd = f.st(yd, B)["pa"]
for t in (1e7, 3e7, 5e7, 7e7, 1e8, 1.2e8):
    y = s.sol(t); F = sum(f.parts(y)); I = integ(0, t, g); fr = Fd + pd*integ(5e7, t, kf, 4001) if t > 5e7 else np.nan
    p_("  %.1e  %.6f   %.9e   %.9e                %.9e       %+.1e     %.9e                      %+.1e" % (t, y[3], f.st(y, B)["pa"], F, I, I/F - 1, fr, fr/F - 1 if t > 5e7 else np.nan))
p_("")
s1 = f.run(B, 0.1, 0.0, 0.0, 2e5, event=False, rtol=1e-11); tz = brentq(lambda t: f.st(s1.sol(t), B)["C"], 1e3, 1e4); yz = s1.sol(tz)
p_("(c) rho_i = 0.1, from rest, Theta_i = 0: C changes sign at t = %.2f, x = %.6f, Delta = %.6f  (C = (a Delta)^2/2 - a x Delta tau (1 - k); for Delta = 1: x = 0.00750)" % (tz, yz[3], m.delta(yz)))
p_("")
p_("(d) linearity in B on the surface x = 0.05 (16 phases): s1/B, s2/B^2, P1/B")
for rho, T in ((0.1, 2e5),):
    row = "  rho_i = %-6g" % rho
    for Bv in (1e-7, 1e-8):
        F = np.empty(16); Pa = np.empty(16)
        for i in range(16):
            r = f.run(Bv, rho, 0.0, 2*np.pi*i/16, T, event=False, rtol=1e-11); y = r.sol(brentq(lambda t: r.sol(t)[3] - 0.05, 0.0, T)); F[i] = sum(f.parts(y)); Pa[i] = f.st(y, Bv)["pa"]
        _, c, sn = f.fourier(F, 2); _, _, sp_ = f.fourier(Pa, 1); row += "   B = %g: %+.6e  %+.4e  %+.6e" % (Bv, sn[0]/Bv, sn[1]/Bv**2, sp_[0]/Bv)
    p_(row)
for Bv in (1e-7, 1e-8):          # for the smaller rho_i the radial background from rest is itself driven by the condensate
    r = f.run(Bv, 0.01, 0.0, 0.0, 2.2e8, event=False, rtol=1e-11); y = r.sol(1e8); p_("  rho_i = 0.01, Theta_i = 0, B = %g: at t = 1e8  x = %.6f, Delta = %.6f, N = %.5f" % (Bv, y[3], m.delta(y), y[0]))
open(__file__.replace(".py", "_cikti.txt"), "w").write("\n".join(out) + "\n")
