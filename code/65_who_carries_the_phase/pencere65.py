# Paper 65: the danger window around the unstable phase. Variant A, mobile brane phase, one absorption released at the
# scales a_p(n) of the fixed-dilution sequences of Paper 64. Delta_0 = delta is scanned on a logarithmic grid on both
# sides of the unstable maximum Delta_0 = 0; the step of the derivative is reduced with delta. A phase is "inside the
# window" if it fails a curvature test of Paper 62 or if |F_iso - 1| > 0.1 (two separate counts). The fraction of the
# circle inside the window is integrated on the grid (trapezoid in delta).
import numpy as np, sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from multiprocessing import Pool
import izo65 as z
out = []
def p_(s=""):
    print(s); out.append(s); sys.stdout.flush()
def point(args):
    a_p, eta, r, d = args; nu0 = z.A0 - d
    h = min(2e-3, abs(d)/20)
    e0 = z.event(z.A0, nu0, eta, a_p, 30.0, "A", r)
    R = [z.event(z.A0 + k*h, nu0, eta, a_p, 30.0, "A", r) for k in (-2, -1, 1, 2)]
    D = lambda i: (R[0][i] - 8*R[1][i] + 8*R[2][i] - R[3][i])/(12*h)
    Laa = (-R[0][0] + 16*R[1][0] - 30*e0[0] + 16*R[2][0] - R[3][0])/(12*h*h)
    T = 1 + D(0)/(4*z.NP); f = (z.F0 + 5*Laa/(24*z.NP**2))/T**2; J = D(1) + D(2); af = e0[1] + e0[2]
    return args, T, f, J, abs(T/J*np.tan(af/2)), af - z.A0, e0[1] - e0[4]
AP = {1: 2.87, 4: 1.157006, 7: 0.938854, 13: 0.769351}
DG = np.logspace(-4, np.log10(np.pi), 70); DS = np.concatenate([-DG[::-1], DG])
if __name__ == "__main__":
    pool = Pool(2); RS = (None, 1.0, 0.3, 0.1, 0.03)
    jobs = [(AP[n], 0.0185, r, d) for n in AP for r in RS for d in DS]
    res = pool.map(point, jobs, chunksize=8)
    np.savez(__file__.replace(".py", "_tarama.npz"), key=np.array([str(x[0]) for x in res]), val=np.array([x[1:] for x in res], float))
    p_("Danger window around the unstable phase, variant A, eta = 0.0185, omega = 30 (140 phases, log-spaced from 1e-4 to pi on each side)")
    p_("fail C: a curvature test of Paper 62 fails;  fail F: |F_iso - 1| > 0.1;  fraction = share of the circle;  edge = largest |delta| that fails")
    p_("P(n) = 1 - (1 - fraction C)^n: probability that at least one of n independent phases falls inside the curvature window")
    p_("   n    a_p     r       kappa    H_p^2  | frac C   edge C   | frac F   edge F   | max |T-1|   F_iso min..max        | P(n)")
    for n in AP:
        for r in RS:
            S = sorted([x for x in res if x[0][0] == AP[n] and x[0][2] == r], key=lambda x: x[0][3]); O = np.array([x[1:] for x in S]); d = np.array([x[0][3] for x in S])
            fc = ((abs(O[:, 0]-1) >= 0.1) | (O[:, 1] <= z.LO) | (O[:, 1] >= z.HI)).astype(float); ff = (abs(O[:, 3]-1) > 0.1).astype(float)
            fr = lambda m: np.trapezoid(m, d)/(2*np.pi); ed = lambda m: abs(d[m > 0]).max() if m.any() else 0.0
            kap = 0.0185*((1+r*r)/(r*r) if r else 1)/z.F2
            p_("  %2d   %.3f   %-6s %8.2f  %6.3f | %.4f   %.4f   | %.4f   %.4f   |  %8.4f    %8.4f..%-9.4f | %.3f" % (n, AP[n], z.rl(r), kap, (1+AP[n]**-4)/3, fr(fc), ed(fc), fr(ff), ed(ff), abs(O[:, 0]-1).max(), O[:, 3].min(), O[:, 3].max(), 1-(1-fr(fc))**n))
    open(__file__.replace(".py", "_cikti.txt"), "w").write("\n".join(out) + "\n")
