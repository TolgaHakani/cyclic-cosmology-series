# Paper 63, third script: two checks asked for by the second reviewer.
#  1. At the reflection-symmetric zeros of J (db = pi) the quadratic response of the phase vanishes as well; the leading response is cubic.
#  2. Sequence coefficients directly from the drift and from L_a at db = pi/2 and a very small modulation (linear regime proper).
import numpy as np, sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import izo63 as z, dizi63 as d
out = []
def p_(s=""):
    print(s); out.append(s); sys.stdout.flush()
p_("1. Zeros of J at db = pi (slow linear travel, release at a = 2.87, fixed radiation density): alpha_f(alpha_0 + x) - alpha_0")
for var, eta in (("A", 0.034128279), ("B", 0.028616461)):
    a0 = np.pi/2; nu = a0 - np.pi
    f = lambda x: z.run(a0 + x, nu, eta, 2.87, 1.0, "rho", var, None)[1] - a0
    c0 = f(0.0); rows = []
    for x in (0.01, 0.005, 0.0025):
        fp, fm = f(x), f(-x); rows.append("x = %-6g: odd part/x^3 = %.6f, even part/x^2 = %+.2e" % (x, 0.5*(fp-fm)/x**3, (0.5*(fp+fm)-c0)/x**2))
    p_("   variant %s, eta = %.9f: drift at x = 0: %+.2e;  " % (var, eta, c0) + ";  ".join(rows))
p_()
p_("2. Coherent sequences, fast travel, fixed radiation density, db = pi/2: kD = drift/eta, kT = L_a/(4 N' eta), -drift/L_a")
p_("   var   n    kD(eta=2e-3)  kD(eta=2e-5)  kT(eta=2e-5)   -drift/L_a(2e-5)   kD/kD(1)   kT/kT(1)")
for var in "AB":
    b = None
    for n, ap in d.cases:
        r3 = d.derivs((var, n, ap, 30.0, "rho", 2e-3, np.pi/2, None)); r5 = d.derivs((var, n, ap, 30.0, "rho", 2e-5, np.pi/2, None))
        kD3 = r3[6]/2e-3; kD = r5[6]/2e-5; kT = r5[2]/(4*d.NP)/2e-5
        if b is None: b = (kD, kT)
        p_("   %s    %2d    %9.3f     %9.3f     %9.3f       %9.4f        %6.2f     %6.2f" % (var, n, kD3, kD, kT, -r5[6]/r5[2], kD/b[0], kT/b[1]))
open(__file__.replace(".py", "_cikti.txt"), "w").write("\n".join(out) + "\n")
