# Paper 70, part 2: runs from rest (lam = 0, B = 1e-7, zero angular momenta, x_i = 0.005) with 64 initial phases; the interference
# potential switches off as the brane modulus drifts outward, p_alpha freezes at a value depending on Theta_i, and the angle keeps moving.
# F(Theta_i) = geometric + direct part at fixed times and on the surfaces x = 0.04 and x = 0.05; Fourier convergence with 16, 32, 64 phases;
# J(0) - 1, J(pi) - 1, <J^2> - 1.  The runs stop before the brane modulus leaves the range x << 1.
# usage: python3 uzun70.py rho_i [B]     (B = 1e-7 by default; B = 1e-8 for the comparison at fixed brane position)
import numpy as np, sys, tam68 as m, f70 as f
from scipy.optimize import brentq
rho = float(sys.argv[1]); out = []; B = float(sys.argv[2]) if len(sys.argv) > 2 else 1e-7
def p_(s=""):
    print(s); out.append(s); sys.stdout.flush()
T, ts = (2e5, [1e3, 1e4, 3e4, 6e4, 1e5]) if rho == 0.1 else ((2.2e8, [1e6, 1e7, 3e7, 5e7, 1e8]) if B == 1e-7 else (1.5e9, [1e7, 1e8, 3e8]))
N = 64; ths = 2*np.pi*np.arange(N)/N; lab = ["t = %.0e" % t for t in ts] + ["x = 0.04", "x = 0.05"]; M = len(lab)
G = np.empty((N, M)); Dp = np.empty((N, M)); Pa = np.empty((N, M)); info = [None]*M; tx = np.empty((N, 2)); qmax = 0.0
for i, th in enumerate(ths):
    s = f.run(B, rho, 0.0, th, T, event=False, rtol=1e-11); assert s.success and s.t[-1] == T and s.sol(T)[3] > 0.05, "the run did not reach x = 0.05"; tx[i] = [brentq(lambda t: s.sol(t)[3] - xs, 0.0, T) for xs in (0.04, 0.05)]
    for j, t in enumerate(list(ts) + list(tx[i])):
        y = s.sol(t); G[i, j], Dp[i, j] = f.parts(y); d = f.st(y, B); Pa[i, j] = d["pa"]; qmax = max(qmax, abs(d["pa"] + d["pn"]), abs(d["pt"] + d["pn"]))
        if i == 0: info[j] = d
p_("rho_i = %g, from rest, B = %g, 64 phases; largest |Q_A|, |Q_B| at the sampled points: %.1e (initially zero)" % (rho, B, qmax))
p_("surfaces: x = 0.04 reached at t = %.4e..%.4e, x = 0.05 at t = %.4e..%.4e over the phases" % (tx[:, 0].min(), tx[:, 0].max(), tx[:, 1].min(), tx[:, 1].max()))
p_("")
p_("at Theta_i = 0:      N        x          Delta      C/A^3")
for j in range(M): p_("  %-9s  %8.5f  %.6f  %.6f  %.5e" % (lab[j], info[j]["N"], info[j]["x"], info[j]["Delta"], info[j]["C"]/info[j]["a3"]))
p_("")
p_("harmonics of F with 64 phases; p_alpha = P0 + P1 sin Theta_i + ...")
p_("             F0           c1           s1 (total)       s1 geometric     s1 direct        s2             s3            P1 (p_alpha)     |P2|/P1")
for j in range(M):
    F0, c, s_ = f.fourier(G[:, j] + Dp[:, j], 4); _, _, sg = f.fourier(G[:, j], 1); _, _, sd = f.fourier(Dp[:, j], 1); _, cp, sp_ = f.fourier(Pa[:, j], 2)
    p_("  %-9s  %+.1e   %+.1e   %+.8e  %+.8e  %+.8e  %+.5e   %+.3e   %+.8e   %.1e" % (lab[j], F0, c[0], s_[0], sg[0], sd[0], s_[1], s_[2], sp_[0], np.hypot(cp[1], sp_[1])/abs(sp_[0])))
p_("")
p_("convergence with the number of phases (harmonics up to n = N/4):  J(0) - 1,  J(pi) - 1,  <J^2> - 1")
for j in range(M):
    row = "  %-9s" % lab[j]
    for n_ in (16, 32, 64):
        a, b, v2, _, _ = f.jstats((G[:, j] + Dp[:, j])[::N//n_], n_//4); row += "   N=%d: %+.6e %+.6e %.6e" % (n_, a, b, v2)
    p_(row)
open(__file__.replace(".py", "_%g%s_cikti.txt" % (rho, "" if B == 1e-7 else "_B%g" % B)), "w").write("\n".join(out) + "\n")
