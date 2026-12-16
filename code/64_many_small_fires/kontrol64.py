# Paper 64, check: the end-point sum rule of Paper 62, kT1 = (1 - 1/X_1)/(4|N'|), for one event of variant A released at
# the scales a_p(n) of dizi64.py, as a function of the travel speed omega; and the same one-event coefficients kD1.
import numpy as np, sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import dizi63 as d
A0 = np.pi/2; N1 = d.N1; eta = 2e-5; h = 2e-3
def one(var, a_p, om, db):
    R = [d.sequence(A0 + k*h, [A0 - db], eta, a_p, om, var) for k in (-2, -1, 0, 1, 2)]
    D = lambda i: (R[0][i] - 8*R[1][i] + 8*R[3][i] - R[4][i])/(12*h)
    return np.exp(R[2][0]), D(0), D(1)
out = []
def p_(s=""):
    print(s); out.append(s)
p_("One event, variant A and B: kT1 against the sum-rule value (1 - 1/X_1)/(4|N'|), and kD1, for three travel speeds")
p_("  var   a_p        omega     X_1       kT1      sum rule   ratio     kD1")
for var in "AB":
    for a_p in (2.87, 1.157006, 0.769351, 0.521479):
        for om in (30.0, 100.0, 300.0):
            X, La, _ = one(var, a_p, om, np.pi/2); _, _, J = one(var, a_p, om, 0.0)
            kT = (La/(4*d.NP))/eta; sr = (1 - 1/X)/(4*N1)
            p_("  %s    %.6f   %5g   %8.4f  %8.4f  %8.4f   %6.3f  %8.4f" % (var, a_p, om, X, kT, sr, kT/sr, (J-1)/eta))
open(__file__.replace(".py", "_cikti.txt"), "w").write("\n".join(out) + "\n")
