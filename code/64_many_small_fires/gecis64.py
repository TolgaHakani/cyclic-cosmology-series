# Paper 64: variant B, coherent phases, eta = 0.0185: where the amplitude test |T - 1| < 0.1 first fails for some phase.
import numpy as np, sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from multiprocessing import Pool
from scipy.optimize import brentq
import dizi64 as z
out = []
def p_(s=""):
    print(s); out.append(s)
if __name__ == "__main__":
    lt = z.lnX1(2.87); pool = Pool(2); NS = (10, 11, 12, 13, 14)
    AP = {n: brentq(lambda a: z.lnX1(a) - lt/n, 0.03, 2.87, xtol=1e-10) for n in NS}
    res = pool.map(z.run, [("B", n, AP[n], 0.0185, "c", np.pi*k/4) for n in NS for k in range(8)], chunksize=2)
    p_("Variant B, coherent brane phases, eta = 0.0185, eight phases, fixed unmodulated dilution: the amplitude test")
    p_("   n    a_p        T min      T max     X_total min..max     pass both tests   phases that pass (units of pi/4)")
    for n in NS:
        S = [r for r in res if r[0][1] == n]; O = np.array([r[1:] for r in S]); ok = (abs(O[:, 1]-1) < 0.1) & (O[:, 2] > z.LO) & (O[:, 2] < z.HI)
        p_("  %2d   %.6f   %.6f   %.6f   %.3f..%.3f        %d/8            %s" % (n, AP[n], O[:, 1].min(), O[:, 1].max(), O[:, 0].min(), O[:, 0].max(), ok.sum(), " ".join(str(round(r[0][5]/(np.pi/4))) for r, o in zip(S, ok) if o)))
    open(__file__.replace(".py", "_cikti.txt"), "w").write("\n".join(out) + "\n")
