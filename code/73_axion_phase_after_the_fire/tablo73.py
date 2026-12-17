"""Paper 73: the full-potential rows for complete conversion at Theta_i = pi/2 (V/rho_r, x, Delta, radiation share),
and the exact special form of the closed solution for f = 1 against the general closed form.
Usage: [J73_RHO=0.01] [J73_B=1e-7] [J73_XS=0.05] python3 tablo73.py
"""
import sys; sys.argv = sys.argv[:1]
import numpy as np, tam68 as m, j73
from dogrula73_lib import surface, closed
r = j73.phase(np.pi/2); assert r["E"][0]
out = ["Paper 73, complete conversion, full potential, Theta_i = pi/2; rho_i = %g, B = %g, x_s = %g" % (j73.rho_i, j73.Bv, j73.XS), "    n    F - F_s            p_alpha/p_s    V/rho_r       x            Delta        1 - radiation share"]
for n, e in zip((6, 7, 8, 10), r["E"][3]):
    out.append("    %-3d  %.9e   %+.6f   %.4e   %.8f   %.6f   %.4e" % (n, e[0], e[1]/r["pas"], e[4], e[2], e[3], 1 - e[5]))
ts, ys = surface(np.pi/2); y2, rr0 = j73.matched(ys, 1.0); Vs = m.V(ys[1:7], j73.Bv, 0.0, "full"); q = m.QQ
Ks = m.Lkf(*y2[1:7], *y2[7:13]); lam = np.arcsinh(np.sqrt(Ks/(rr0 + Vs)))/np.sqrt(Ks/3)
D = 2*ys[1] - 4*q*ys[3]**2; sgd, U = ys[8], ys[10]; om = (sgd - 4*q*ys[3]*U)/D; mu = np.sqrt(om*om + 2*q/D*U*U); T = np.tanh(mu*lam)/mu
Fx = m.AS*(sgd*T/(1 + om*om*T*T) - 2*q*om*U*U*T**3/(1 + om*om*T*T)**2); Fc, xc, Dc = closed(y2, rr0 + Vs, np.inf)
Hs = np.sqrt((m.Lkf(*ys[1:7], *ys[7:13]) + Vs)/3)
out += ["    f = 1, free regime, infinite time: special form %.12e   general closed form %.12e   alpha'_s/H_s %.12e   lambda_inf H_s %.10f   x_inf %.8f   Delta_inf %.6f" % (Fx, Fc, m.AS*sgd/Hs, lam*Hs, xc, Dc),
        "    x_inf from the special form: %.10f" % (ys[3] - U*om*T*T/(1 + om*om*T*T))]
print("\n".join(out)); open("tablo73_%s_cikti.txt" % j73.TAG, "w").write("\n".join(out) + "\n")
