# Paper 62 (draft), third script: matched benchmark. N'(alpha0) and N''(alpha0) are taken from the same corner and the same
# phase of Paper 56 (file ince56.npz of its code archive: N(alpha0) at 720 phases; corner "m52": rho = 1/6, A_w = 3,
# beta = 0.03, r = 1, theta = 28.9 deg), and combined with the response (L_a, L_aa) of the scan of carpisma62b.py.
# The toy potential depends only on the relative phase db, so L_a and L_aa do not depend on alpha0 itself.
import numpy as np, sys, os
here = os.path.dirname(os.path.abspath(__file__))
out = []
def p_(s=""):
    print(s); out.append(s)
LO, HI = -11.1, 9.3
d = np.load(os.path.join(here, "ince56.npz")); al = d["al"]; M = len(al); h = al[1] - al[0]
S = np.load(os.path.join(here, "carpisma62b_tarama.npz"))
def derivs(N, k):                       # periodic five-point differences with a step of k samples
    r = lambda j: np.roll(N, -j*k)
    N1 = (r(-2) - 8*r(-1) + 8*r(1) - r(2))/(12*k*h); N2 = (-r(-2) + 16*r(-1) - 30*N + 16*r(1) - r(2))/(12*(k*h)**2)
    return N1, N2
p_("1. Conversion of Paper 56, corner by corner (720 phases; derivatives with steps of 4 and 8 samples)")
corners = {}
for name in ("m52", "tipik", "enkotu", "kucuk"):
    N = d[name + "_N"]; N1a, N2a = derivs(N, 4); N1b, N2b = derivs(N, 8)
    f0 = (5/6)*N2a/N1a**2; f0b = (5/6)*N2b/N1b**2
    ok = (f0 > LO) & (f0 < HI) & (abs(f0 - f0b) < 0.5)
    corners[name] = (N1a, N2a, f0, ok)
    i90 = M//4
    p_("   %-7s N'(pi/2) = %+.5f, f0(pi/2) = %+.2f; phases with f0 inside Planck and stable under the step: %d of %d; there |N'| = %.4f-%.4f (median %.4f), f0 median %+.2f"
       % (name, N1a[i90], f0[i90], ok.sum(), M, abs(N1a[ok]).min(), abs(N1a[ok]).max(), np.median(abs(N1a[ok])), np.median(f0[ok])))
p_()
p_("2. Matched test: phases alpha0 whose own f0 lies inside the Planck 1 sigma interval (-6.0 < f0 < 4.2), each with its own N' and N'';")
p_("   every sampled history and relative phase (both signs);  T = 1 + L_a/(4N'),  f_NL = [f0 + 5 L_aa/(24 N'^2)]/T^2")
p_("   P: T > 0 and final f_NL inside the 2 sigma interval for all;  T: |T-1| < 0.1 for all;  then max |T-1| and max |f_NL - f0| among the histories with T > 0.5")
etas = np.unique(S["eta"])
for name in ("m52", "tipik", "enkotu", "kucuk"):
    N1a, N2a, f0, ok = corners[name]; inn = ok & (f0 > -6.0) & (f0 < 4.2); n1 = N1a[inn][:, None]; f00 = f0[inn][:, None]
    p_("   corner %s: %d interior phases, |N'| = %.4f-%.4f" % (name, inn.sum(), abs(n1).min(), abs(n1).max()))
    p_("     eta        " + "  ".join("%-7g" % e for e in etas))
    for var in "AB":
        rowP = []; rowT = []; mT = []; mF = []
        for e in etas:
            m = (S["var"] == var) & (S["eta"] == e)
            La = np.concatenate([S["La"][m], -S["La"][m]])[None, :]; Laa = np.concatenate([S["Laa"][m], S["Laa"][m]])[None, :]
            T = 1 + La/(4*n1); f = (f00 + 5*Laa/(24*n1**2))/T**2
            rowP.append(((T > 0) & (f > LO) & (f < HI)).all()); rowT.append((abs(T - 1) < 0.1).all())
            g = T > 0.5; mT.append(abs(T - 1).max()); mF.append(abs(f - f00)[g].max())
        p_("     %s P        " % var + "  ".join("%-7s" % ("pass" if x else "FAIL") for x in rowP))
        p_("     %s T        " % var + "  ".join("%-7s" % ("pass" if x else "FAIL") for x in rowT))
        p_("     %s max|T-1| " % var + "  ".join("%-7.3f" % x for x in mT))
        p_("     %s max|df|  " % var + "  ".join("%-7.2f" % x for x in mF))
p_()
p_("3. Model-independent targets with matched values (corner m52): |L_a| < 0.4 |N'|;  at T = 1: (LO - f0) 24 N'^2/5 < L_aa < (HI - f0) 24 N'^2/5")
N1a, N2a, f0, ok = corners["m52"]
lim1 = 0.4*abs(N1a[ok]); lo2 = (LO - f0[ok])*24*N1a[ok]**2/5; hi2 = (HI - f0[ok])*24*N1a[ok]**2/5
p_("   over the %d allowed phases: |L_a| limit %.4f-%.4f (median %.4f); width of the L_aa interval %.4f-%.4f (median %.4f); lower edge %.4f..%.4f, upper edge %.4f..%.4f"
   % (ok.sum(), lim1.min(), lim1.max(), np.median(lim1), (hi2-lo2).min(), (hi2-lo2).max(), np.median(hi2-lo2), lo2.min(), lo2.max(), hi2.min(), hi2.max()))
open(__file__.replace(".py", "_cikti.txt"), "w").write("\n".join(out) + "\n")
