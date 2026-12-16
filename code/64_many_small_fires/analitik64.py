# Paper 64: the two closed forms proposed by the second reviewer system, tested against the integration.
#  A (end point), small events, instantaneous transfer, radiation domination: kD1 = 3 a_p^4/(4 f^2) = 13.5 a_p^4, so that
#     n kD1 -> 13.5 ln X at fixed dilution;
#  B (path), fast travel: kT1 = 26/(15|N'|) sqrt(2R/3)/omega, R = 1 - 1/X_1.
import numpy as np, sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from multiprocessing import Pool
from scipy.optimize import brentq
import dizi63 as d
from uzun64 import coef, lnX1
out = []
def p_(s=""):
    print(s); out.append(s); sys.stdout.flush()
if __name__ == "__main__":
    pool = Pool(2); lt = lnX1(2.87, 30.0); f2 = d.F2
    jobs = []; CASES = [(om, n) for om in (30.0, 100.0, 300.0, 1000.0) for n in (1, 13, 49, 400)] + [(3000.0, 400), (10000.0, 1000)]
    for om, n in CASES:
        a = brentq(lambda a_: lnX1(a_, om) - lt/n, 0.0201, 4.0, xtol=1e-12)
        jobs += [("A", 1, a, om, n), ("B", 1, a, om, n)]
    res = pool.map(coef, [j[:4] for j in jobs], chunksize=1)
    T = {(j[0], j[3], j[4]): (j[2], r[1], r[2]) for j, r in zip(jobs, res)}
    p_("Closed forms against the integration (one event at a_p(n, omega); ln X_total = %.6f; 13.5 ln X = %.3f)" % (lt, 13.5*lt))
    p_("   omega     n     a_p       | A: kD1     13.5 a_p^4   ratio    n kD1    n kT1  | B: omega n kT1   26/(15|N'|) n sqrt(2R/3)   ratio")
    for om, n in CASES:
        a, kDA, kTA = T[("A", om, n)]; _, _, kTB = T[("B", om, n)]; R = 1 - np.exp(-lt/n); cf = 26/(15*d.N1)*n*np.sqrt(2*R/3)
        p_("   %5g   %4d   %.5f    |  %9.4f  %9.4f   %6.3f  %8.3f  %7.3f |   %9.2f        %9.2f            %6.3f" % (om, n, a, kDA, 3*a**4/(4*f2), kDA/(3*a**4/(4*f2)), n*kDA, n*kTA, om*n*kTB, cf, om*n*kTB/cf))
    open(__file__.replace(".py", "_cikti.txt"), "w").write("\n".join(out) + "\n")
