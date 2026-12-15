# -*- coding: utf-8 -*-
# tekkaynak61.py -- is there a second source at CMB scales, and how far may the response b of a rekindling differ from 1? (H45)
import numpy as np
out = []
def p_(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); out.append(s)

# ---------- (i) is there a second source, and how far may b differ from 1? ----------
p_("(i) second light field: spectral index of the axion of T on the edge solution (z = a/t), next to that of the axion of S (z = a/s)")
for thd, n, m in ((28.9, 1.5168, 1.4503), (28.7, 1.5226, 1.4438)):
    eps = n*n + m*m/3
    pS = (1 - 2*n)/(eps - 1); pT = (1 - 2*m/3)/(eps - 1)
    p_("   theta=%.1f: S-axion n-1 = %+.4f    T-axion n-1 = %+.3f  -> power at CMB scales relative to a scale 60 e-folds smaller: e^(-%.0f)"
       % (thd, 3 - abs(2*pS - 1), 3 - abs(2*pT - 1), 60*(3 - abs(2*pT - 1))))
p_("    single source at CMB scales: the T-axion is steeply blue.")
p_("    if the deposited energy depends on the S-axion, zeta_i = b zeta_0 and b can differ from 1; any T != 1 rescales the amplitude (H_wall x 1/|T|, to be checked against Paper 52) and shifts f_NL:")
def fvis(f0, F, b): T = F + (1-F)*b; V = F*(1-F)*(1-b)**2; return f0/T + 10*V/(3*T*T)
F = 0.0145
p_("    F = %.4f; Planck 2 sigma: -11.1 < f_NL < 9.3; Paper 56: median -2.7, 68%%: -7.4 to +2.6, 95%%: -10.6 to +7.4" % F)
lo, hi = -11.1, 9.3; A = 10*F/(3*(1-F))
# f_vis = f0/T + A (1-T)^2/T^2 with T = F + (1-F) b; the boundaries f_vis = u solve (A-u) T^2 + (f0-2A) T + A = 0
for f0 in (-10.6, -7.4, -2.7, 2.6, 7.4):
    roots = []
    for u in (lo, hi):
        a_, b_, c_ = A-u, f0-2*A, A; disc = b_*b_ - 4*a_*c_
        if disc >= 0:
            for sg in (1, -1):
                T = (-b_ + sg*np.sqrt(disc))/(2*a_); b = (T-F)/(1-F)
                if b >= 0: roots.append(b)
    roots = sorted(roots); pts = [0] + roots + [50]; iv = []
    for x, y in zip(pts[:-1], pts[1:]):
        mid = (x+y)/2 if y < 50 else x+1
        if mid > 0 and lo < fvis(f0, F, mid) < hi: iv.append((x, y))
    p_("    f0 = %+5.1f: allowed b: " % f0 + ", ".join(("%.6f < b < %.6f" % (x, y)) if y < 50 else ("b > %.5f" % x) for x, y in iv)
       + "    (f_NL at b=0.5: %+.1f, at b=2: %+.1f)" % (fvis(f0, F, 0.5), fvis(f0, F, 2.0)))
b = 0.003; T = F + (1-F)*b
p_("    small-response branch for f0 = -2.7, e.g. b = 0.003: T = %.5f, power ratio %.3e, f_NL = %+.3f; restoring the power needs H_wall x %.1f" % (T, T*T, fvis(-2.7, F, b), 1/T))
open(__file__.replace(".py", "_cikti.txt"), "w", encoding="utf-8").write("\n".join(out)+"\n")
