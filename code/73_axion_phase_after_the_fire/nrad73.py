"""Paper 73: dependence of the produced radiation on the initial phase.
N_rad = N_s + (1/4) ln rho_r,s (up to a common constant), rho_r,s = f K_rad,s (energy-conserving matching) or r E_s (external).
Derivative with respect to Theta_i from 64 phases by Fourier differentiation.
Usage: [J73_RHO=0.01] [J73_B=1e-7] [J73_XS=0.05] python3 nrad73.py
"""
import numpy as np, tam68 as m, f70
from dogrula73_lib import surface, Bv, rho_i, XS
NPH, NM = 64, 16
def dfour(v, th0):
    """d v / d Theta at th0 from equally spaced samples, harmonics up to NM."""
    _, c, s = f70.fourier(v, NM); n = np.arange(1, NM + 1)
    return np.sum(n*(-c*np.sin(n*th0) + s*np.cos(n*th0)))
def d2four(v, th0):
    _, c, s = f70.fourier(v, NM); n = np.arange(1, NM + 1)
    return -np.sum(n*n*(c*np.cos(n*th0) + s*np.sin(n*th0)))
Ns, Kr, Es, ts = [], [], [], []
for j in range(NPH):
    t, ys = surface(2*np.pi*j/NPH); q = m.QQ; s_, sg, x, u, pr, pi_ = ys[1:7]; sd, sgd, xd, ud, prd, pid = ys[7:13]
    D = 2*s_ - 4*q*x*x; rho = np.hypot(pr, pi_); rhod = (pr*prd + pi_*pid)/rho; Dd = 2*sd - 8*q*x*xd
    Ns.append(ys[0]); Kr.append(Dd**2/(4*D*D) + (2*q/D)*xd*xd + rhod**2); Es.append(m.Lkf(*ys[1:7], *ys[7:13]) + m.V(ys[1:7], Bv, 0.0, "full")); ts.append(t)
Ns, Kr, Es, ts = map(np.array, (Ns, Kr, Es, ts))
out = ["Paper 73, radiation produced against the initial phase; rho_i = %g, B = %g, surface x = %g, %d phases, harmonics up to %d" % (rho_i, Bv, XS, NPH, NM),
       "    N_s: %.9f .. %.9f    ln K_rad,s: %.9f .. %.9f    t_s: %.6e .. %.6e" % (Ns.min(), Ns.max(), np.log(Kr).min(), np.log(Kr).max(), ts.min(), ts.max()),
       "    quantity                                   d/dTheta_i at 0      pi/2            pi            3pi/2          max |d/dTheta_i| on the 64 points"]
for name, v in (("N_s", Ns), ("(1/4) ln K_rad,s", 0.25*np.log(Kr)), ("N_rad = N_s + (1/4) ln K_rad,s  (M-B)", Ns + 0.25*np.log(Kr)), ("N_rad = N_s + (1/4) ln E_s  (external)", Ns + 0.25*np.log(Es))):
    d = [dfour(v, a) for a in (0, np.pi/2, np.pi, 1.5*np.pi)]; mx = max(abs(dfour(v, 2*np.pi*j/NPH)) for j in range(NPH))
    out.append("    %-40s  %+.8e  %+.8e  %+.8e  %+.8e   %.8e" % ((name,) + tuple(d) + (mx,)))
    out.append("    %-40s  %+.8e  %+.8e  %+.8e  %+.8e   (second derivative)" % (("",) + tuple(d2four(v, a) for a in (0, np.pi/2, np.pi, 1.5*np.pi))))
# Conditional illustration with the reference values of Paper 52 (n_1 = 0.0615, f_NL = +3.4 at the extremum): N'_52 = -/+ 0.0615,
# N''_52 = (6/5) f_NL N'_52^2; contributions added as if they belonged to successive, non-overlapping stages of expansion.
v = Ns + 0.25*np.log(Kr); n1, fnl = 0.0615, 3.4; n2 = 1.2*fnl*n1*n1; a1, a2 = dfour(v, np.pi/2), d2four(v, np.pi/2)
out.append("    conditional sum with Paper 52 at Theta_i = pi/2 (N''_52 = %.6f):" % n2)
for name, sg in (("same orientation", -1.0), ("opposite orientation", +1.0)):
    t1 = sg*n1 + a1; out.append("      %-22s N'_tot = %+.8f   amplitude ratio %.5f   power ratio %.5f   f_NL = %.4f" % (name, t1, abs(t1)/n1, (t1/n1)**2, (5/6)*(n2 + a2)/t1**2))
print("\n".join(out)); open("nrad73_%g_B%g%s_cikti.txt" % (rho_i, Bv, "" if XS == 0.05 else "_x%g" % XS), "w").write("\n".join(out) + "\n")
