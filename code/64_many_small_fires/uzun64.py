# Paper 64, long sequences and the order of limits: coherent linear coefficients at fixed unmodulated dilution for
# n up to 1000 (full sequences for n <= 400, n times the one-event coefficient beyond), and the dependence on the
# travel speed omega at n = 49 and n = 400. Also the smallest dilution of one event in this matching prescription.
import numpy as np, sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from multiprocessing import Pool
from scipy.optimize import brentq
import dizi63 as d
A0 = np.pi/2; eta = 2e-5; h = 2e-3
out = []
def p_(s=""):
    print(s); out.append(s); sys.stdout.flush()
def lnX1(a_p, om): return d.event(A0, 0.0, 0.0, 0.0, a_p, om, "A")[0]
def coef(args):
    var, n, a_p, om = args; r = []
    for db in (0.0, np.pi/2):
        R = [d.sequence(A0 + k*h, [A0 - db]*n, eta, a_p, om, var) for k in (-2, -1, 1, 2)]
        D = lambda i: (R[0][i] - 8*R[1][i] + 8*R[2][i] - R[3][i])/(12*h)
        r.append((D(0), D(1)))
    return args, (r[0][1]-1)/eta, (r[1][0]/(4*d.NP))/eta
if __name__ == "__main__":
    pool = Pool(2); lt = lnX1(2.87, 30.0)
    ap = lambda n, om, lt_: 2.87 if n == 1 else brentq(lambda a: lnX1(a, om) - lt_/n, 0.0201, 2.87, xtol=1e-12)
    NS = (13, 25, 36, 49, 100, 200, 400, 800, 1000)
    AP = {n: ap(n, 30.0, lt) for n in NS}
    jobs = [(v, n, AP[n], 30.0) for v in "AB" for n in NS if n <= 400] + [(v, 1, AP[n], 30.0) for v in "AB" for n in NS]
    res = dict((r[0], r[1:]) for r in pool.map(coef, jobs, chunksize=1))
    p_("1. Coherent linear coefficients at fixed unmodulated dilution X = %.4f, omega = 30 (full: whole sequence; sum: n x one event)" % np.exp(lt))
    p_("     n     a_p        A kD full   A kD sum   A kT full   A kT sum  |  B kD full   B kD sum   B kT full   B kT sum   | kT sum rule A, (1-1/X1) n/(4|N'|)")
    for n in NS:
        row = "  %4d   %.5f  " % (n, AP[n])
        for v in "AB":
            s = res[(v, 1, AP[n], 30.0)]; f = res.get((v, n, AP[n], 30.0))
            row += ("  %8.3f" % f[0] if f else "         -") + "   %8.3f" % (n*s[0]) + ("   %8.3f" % f[1] if f else "          -") + "   %8.3f  %s" % (n*s[1], "|" if v == "A" else "")
        row += "  |  %7.3f" % (n*(1-np.exp(-lt/n))/(4*d.N1))
        p_(row)
    p_()
    p_("   smallest dilution of one event at omega = 30 (release at the starting scale 0.02): ln X1 = %.8f, so n <= %d" % (lnX1(0.0201, 30.0), int(lt/lnX1(0.0201, 30.0))))
    p_("   instantaneous-transfer limit of the end-point rule: ln X/(4|N'|) = %.3f" % (lt/(4*d.N1)))
    p_()
    p_("2. Travel speed (coherent, n x one event; the dilution of the reference is kept at ln X = %.6f for every omega)" % lt)
    p_("    omega     n     a_p        A kD       A kT      B kD      B kT     omega*B kT")
    j2 = []
    for om in (30.0, 100.0, 300.0, 1000.0):
        for n in (1, 49, 400):
            a = ap(n, om, lt) if n > 1 else brentq(lambda a_: lnX1(a_, om) - lt, 1.0, 4.0, xtol=1e-12)
            j2 += [(v, 1, a, om, n) for v in "AB"]
    r2 = pool.map(coef, [j[:4] for j in j2], chunksize=1)
    T = {(j[0], j[3], j[4]): (j[2], r[1], r[2]) for j, r in zip(j2, r2)}
    for om in (30.0, 100.0, 300.0, 1000.0):
        for n in (1, 49, 400):
            a, kDA, kTA = T[("A", om, n)]; _, kDB, kTB = T[("B", om, n)]
            p_("   %5g   %4d   %.5f   %8.3f  %8.3f  %8.4f  %8.4f   %8.2f" % (om, n, a, n*kDA, n*kTA, n*kDB, n*kTB, om*n*kTB))
    open(__file__.replace(".py", "_cikti.txt"), "w").write("\n".join(out) + "\n")
