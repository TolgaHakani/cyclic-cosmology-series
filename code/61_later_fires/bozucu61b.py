# -*- coding: utf-8 -*-
# bozucu61b.py -- cap on the multiplication factor per rekindling, continuum calculation (replaces the grid scan of bozucu61.py)
# Background H^2 = a^-4 + 1 (H_v = 1), constant nucleation rate, luminal walls:
#   I(N) = Gamma (4 pi/3) int dt' a^3 (eta - eta')^3.   Sharpness: d ln I/dN (equals dI/dN at I = 1).   X = 1 + a_p^4.
import numpy as np
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq
out = []
def p_(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); out.append(s)
N = np.linspace(-9, 9, 36001); a = np.exp(N); H = np.sqrt(a**-4 + 1); dN = N[1]-N[0]
f_eta = 1/(a*H); eta = np.concatenate([[0], np.cumsum((f_eta[1:]+f_eta[:-1])/2*dN)]) + a[0]
w = a**3/H; idx = np.arange(200, len(N), 20); J = []
for j in idx:
    y = w[:j+1]*(eta[j]-eta[:j+1])**3; J.append((4*np.pi/3)*(np.sum((y[1:]+y[:-1])/2)*dN))
Ns = N[idx]; lnJ = CubicSpline(Ns, np.log(np.array(J)))
p_("check: d ln I/dN deep in the radiation era = %.6f (exact 8)" % float(lnJ(-5.0, 1)))
def cap(dmax, c=1.0, mode="lnI"):
    g = lambda Np: lnJ(Np, 1)*(c if mode == "I" else 1.0) - 1/dmax
    if g(-6)*g(6) > 0: return None, None
    Np = brentq(g, -6, 6); return 1 + np.exp(4*Np), c/np.exp(float(lnJ(Np)))
p_("delta_max   X cap        Gamma/H_v^4   SM copy (prod X >= 69.159)   single photon (>= 41.121)")
for d in (0.14, 0.16, 0.19):
    X, G = cap(d)
    p_("%.2f        %.9f  %-12.5f  %-27d  %d   [ln ratio: %.5f, %.5f]" % (d, X, G, int(np.ceil(np.log(7.4/0.107)/np.log(X))), int(np.ceil(np.log(4.4/0.107)/np.log(X))),
        np.log(7.4/0.107)/np.log(X), np.log(4.4/0.107)/np.log(X)))
p_("sensitivity to the percolation criterion I = c:")
for mode in ("lnI", "I"):
    for c in (0.34, 1.0, 3.0):
        p_("   sharpness d%s/dN, c = %.2f: " % (mode, c) + "  ".join("delta<%.2f: %s" % (d, ("%.4f" % cap(d, c, mode)[0]) if cap(d, c, mode)[0] else "no solution") for d in (0.14, 0.16, 0.19)))
open(__file__.replace(".py", "_cikti.txt"), "w", encoding="utf-8").write("\n".join(out)+"\n")
