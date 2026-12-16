# Paper 64: the axion phase and the conditional isocurvature through sequences of absorptions AT FIXED TOTAL DILUTION.
# Model, units and matching prescription: dizi63.py (Paper 63) / dizi62.py (Paper 62). New here: for every n the release
# scale a_p(n) is solved so that the unmodulated total dilution is the same, X_total = X_1(a_p = 2.87), n = 1 ... 49;
# linear coefficients for coherent brane phases, statistics over independent brane phases, and the single-event
# coefficients at the same a_p(n) for comparison.
import numpy as np, sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from multiprocessing import Pool
from scipy.optimize import brentq
import dizi63 as d
NP, LO, HI, F0 = d.NP, d.LO, d.HI, d.F0
OM = 30.0; A0 = np.pi/2
out = []
def p_(s=""):
    print(s); out.append(s); sys.stdout.flush()
def lnX1(a_p): return d.event(A0, 0.0, 0.0, 0.0, a_p, OM, "A")[0]
def run(args):
    var, n, a_p, eta, kind, par = args          # kind "c": par = db (same phase), kind "i": par = seed (independent phases)
    if kind == "c": nus = [A0 - par]*n
    else:
        rng = np.random.default_rng(1000*n + par); nus = list(A0 - rng.uniform(0, 2*np.pi, n))
    L0, af, ac, ts = d.sequence(A0, nus, eta, a_p, OM, var)
    h = 2e-3; R = [d.sequence(A0 + k*h, nus, eta, a_p, OM, var) for k in (-2, -1, 0, 1, 2)]
    D = lambda i: (R[0][i] - 8*R[1][i] + 8*R[3][i] - R[4][i])/(12*h)
    Laa = (-R[0][0] + 16*R[1][0] - 30*R[2][0] + 16*R[3][0] - R[4][0])/(12*h*h)
    La, J, Jc = D(0), D(1), D(2); T = 1 + La/(4*NP); f = (F0 + 5*Laa/(24*NP**2))/T**2
    return args, np.exp(L0), T, f, J, Jc, af - A0, abs(T/J*np.tan(af/2))
NS = (1, 2, 4, 7, 13, 25, 49)
if __name__ == "__main__":
    part = sys.argv[1] if len(sys.argv) > 1 else "all"
    lt = lnX1(2.87)
    AP = {n: (2.87 if n == 1 else brentq(lambda a: lnX1(a) - lt/n, 0.03, 2.87, xtol=1e-10)) for n in NS}
    pool = Pool(2); jobs = []
    if part in ("all", "c"):
        jobs += [(v, n, AP[n], 2e-5, "c", db) for v in "AB" for n in NS for db in (0.0, np.pi/2)]
        jobs += [(v, 1, AP[n], 2e-5, "c", db) for v in "AB" for n in NS[1:] for db in (0.0, np.pi/2)]      # single event at a_p(n)
        jobs += [(v, n, AP[n], e, "c", np.pi*k/4) for v in "AB" for n in NS for e in (0.007, 0.0185) for k in range(8)]
    if part in ("all", "i"):
        jobs += [(v, n, AP[n], e, "i", s) for v in "AB" for n in NS[1:] for e in (2e-4, 0.0185) for s in range(48)]
    res = pool.map(run, jobs, chunksize=2)
    G = lambda **k: [r for r in res if all(dict(zip(("var", "n", "a_p", "eta", "kind", "par"), r[0]))[q] == w for q, w in k.items())]
    p_("Sequences of n absorptions at fixed total dilution (fast travel omega = %g, alpha_0 = pi/2, N' = %.4f)" % (OM, NP))
    p_("target: ln X_total = %.6f, X_total = %.3f (one event released at a = 2.87, no modulation)" % (lt, np.exp(lt)))
    p_("   n    a_p(n)      X per event")
    for n in NS: p_("  %2d   %.6f    %.5f" % (n, AP[n], np.exp(lt/n)))
    p_()
    if part in ("all", "c"):
        p_("1. Coherent brane phases, linear coefficients (eta = 2e-5): J - 1 = kD eta cos(D), T - 1 = kT eta sin(D)")
        p_("   kD1, kT1: one event released at the same a_p(n); 'sum' = n times the one-event coefficient")
        p_("   var   n    X_total     kD        kT       kD/kD(1)  kT/kT(1)    kD1       kT1      kD/(n kD1)  kT/(n kT1)")
        for v in "AB":
            b = None
            for n in NS:
                c0 = [r for r in G(var=v, n=n, eta=2e-5, kind="c") if r[0][2] == AP[n]]
                r0 = [r for r in c0 if r[0][5] == 0.0][0]; r1 = [r for r in c0 if r[0][5] != 0.0][0]
                kD = (r0[4]-1)/2e-5; kT = (r1[2]-1)/2e-5
                if n == 1: b = (kD, kT); kD1, kT1 = kD, kT
                else:
                    s0 = [r for r in res if r[0][:2] == (v, 1) and r[0][2] == AP[n] and r[0][3] == 2e-5]
                    kD1 = ([r for r in s0 if r[0][5] == 0.0][0][4]-1)/2e-5; kT1 = ([r for r in s0 if r[0][5] != 0.0][0][2]-1)/2e-5
                p_("   %s    %2d   %8.3f  %8.3f  %8.3f   %7.3f   %7.3f   %8.4f  %8.4f   %7.3f     %7.3f" % (v, n, r1[1], kD, kT, kD/b[0], kT/b[1], kD1, kT1, kD/(n*kD1), kT/(n*kT1)))
        p_()
        p_("2. Coherent brane phases, eight phases: ranges, and the histories that pass both curvature tests (|T-1| < 0.1, %.1f < f_NL < %.1f)" % (LO, HI))
        p_("   var   n   eta        J min..max          T min..max        F_iso min..max      pass   F_iso of the passing")
        for v in "AB":
            for n in NS:
                for e in (0.007, 0.0185):
                    S = [r for r in G(var=v, n=n, eta=e, kind="c") if r[0][2] == AP[n]]
                    O = np.array([r[1:] for r in S]); ok = (abs(O[:, 1]-1) < 0.1) & (O[:, 2] > LO) & (O[:, 2] < HI)
                    p_("   %s    %2d   %-7g  %7.3f..%-8.3f  %7.3f..%-7.3f  %8.3f..%-9.3f  %2d/%-2d  %s" % (v, n, e, O[:, 3].min(), O[:, 3].max(), O[:, 1].min(), O[:, 1].max(), O[:, 6].min(), O[:, 6].max(), ok.sum(), len(S), ("%.3f..%.3f" % (O[ok, 6].min(), O[ok, 6].max())) if ok.any() else "-"))
        p_()
    if part in ("all", "i"):
        p_("3. Independent brane phases, 48 draws per n")
        p_("   linear (eta = 2e-4): rms of (J-1)/eta and (T-1)/eta;   eta = 0.0185: T, F_iso quantiles, pass fraction, F_iso of the passing")
        p_("   var   n   rms(J-1)/eta  rms(T-1)/eta  ratio |  T min..max     F_iso 16% / 50% / 84%    min..max        pass   F_iso of the passing")
        for v in "AB":
            for n in NS[1:]:
                S = np.array([r[1:] for r in G(var=v, n=n, eta=2e-4, kind="i")]); rJ = np.sqrt(np.mean((S[:, 3]-1)**2))/2e-4; rT = np.sqrt(np.mean((S[:, 1]-1)**2))/2e-4
                O = np.array([r[1:] for r in G(var=v, n=n, eta=0.0185, kind="i")]); ok = (abs(O[:, 1]-1) < 0.1) & (O[:, 2] > LO) & (O[:, 2] < HI)
                q = np.percentile(O[:, 6], [16, 50, 84])
                p_("   %s    %2d   %9.3f    %9.3f   %6.2f  | %6.3f..%-6.3f  %6.3f / %6.3f / %6.3f   %6.3f..%-7.3f  %2d/%-2d  %s" % (v, n, rJ, rT, rJ/rT, O[:, 1].min(), O[:, 1].max(), q[0], q[1], q[2], O[:, 6].min(), O[:, 6].max(), ok.sum(), len(O), ("%.3f..%.3f" % (O[ok, 6].min(), O[ok, 6].max())) if ok.any() else "-"))
    tag = "" if part == "all" else "_" + part
    np.savez(__file__.replace(".py", tag + "_tarama.npz"), key=np.array([str(r[0]) for r in res]), val=np.array([r[1:] for r in res], float))
    open(__file__.replace(".py", tag + "_cikti.txt"), "w").write("\n".join(out) + "\n")
