# Paper 70, part 1: transfer of the initial phase at the first crossing of the boundary (lam = 0, zero angular momenta, x_i = 0.005).
# (a) the two shifts and periodicity, checked on F directly; (b) harmonics of F(Theta_i) from 16 phases, geometric and direct parts
# integrated separately; (c) the double integral S = int C/A^3 int A^3 Lambda on the Theta_i = 0 trajectory against s1.
import numpy as np, sys, tam68 as m, f70 as f
from scipy.integrate import cumulative_trapezoid, simpson
out = []
def p_(s=""):
    print(s); out.append(s); sys.stdout.flush()
B = 1e-7
def Fc(rho, xd, th, **kw):
    s = f.run(B, rho, xd, th, 2e4, **kw); assert len(s.t_events[0]) == 1; g, d = f.parts(s.y[:, -1]); return g + d, s.t[-1]
p_("(a) F = alpha_c - alpha_i at the first crossing, rho_i = 0.1, x'_i = -5e-6, B = 1e-7: invariance under the two shifts and periodicity")
F0, t0 = Fc(0.1, -5e-6, 1.0)
for lab, kw, th in (("reference: alpha_i = 1, nu_i = 0, vartheta_i = 0", {}, 1.0), ("shift A by 0.7: alpha_i = 1.7, nu_i = 0.7", dict(nu0=0.7), 1.7), ("shift B by 0.7: nu_i = 0.7, vartheta_i = 0.7", dict(nu0=0.7, vth0=0.7), 1.0),
                    ("alpha_i -> alpha_i + 2 pi", {}, 1.0 + 2*np.pi), ("same Theta_i from nu_i = -0.4, vartheta_i = 0.6, alpha_i = 0", dict(nu0=-0.4, vth0=0.6), 0.0), ("different Theta_i: alpha_i = 1.7 only", {}, 1.7)):
    F, t = Fc(0.1, -5e-6, th, **kw); p_("    %-62s F = %+.12e   F - F_ref = %+.2e   t_c - t_c,ref = %+.1e" % (lab, F, F - F0, t - t0))
p_("")
p_("(b) F(Theta_i) = F0 + sum c_n cos n Theta_i + s_n sin n Theta_i, 16 phases;  J - 1 = F'(Theta_i);  <J> = 1 exactly;  <J^2> - 1 = (1/2) sum n^2 (c_n^2 + s_n^2)")
p_("  B       rho_i   x'_i     t_c (min..max)        F0/B         c1/B          s1/B            s2/B          geometric s1/B   direct s1/B     (<J^2>-1)/B^2")
res = {}
for Bv in (1e-7, 1e-8):
    for rho in (0.1, 0.01, 0.003):
        for xd in (-5e-6, -1e-6):
            G = np.empty(16); Dp = np.empty(16); tc = np.empty(16); ok = True
            for i in range(16):
                s = f.run(Bv, rho, xd, 2*np.pi*i/16, 2e4)
                if len(s.t_events[0]) != 1: ok = False; break
                G[i], Dp[i] = f.parts(s.y[:, -1]); tc[i] = s.t[-1]
            if not ok: p_("  %-6g  %-6g  %-7g  no crossing of the boundary within t = 2e4" % (Bv, rho, xd)); continue
            F0_, c, s_ = f.fourier(G + Dp, 4); _, cg, sg = f.fourier(G, 1); _, cd, sd = f.fourier(Dp, 1); n = np.arange(1, 5); res[(Bv, rho, xd)] = s_[0]/Bv
            p_("  %-6g  %-6g  %-7g  %.3f..%.3f  %+.2e   %+.3e   %+.9e  %+.5e  %+.9e  %+.9e  %.6e" % (Bv, rho, xd, tc.min(), tc.max(), F0_/Bv, c[0]/Bv, s_[0]/Bv, s_[1]/Bv, sg[0]/Bv, sd[0]/Bv,
               0.5*np.sum(n**2*(c**2 + s_**2))/Bv**2))
p_("")
p_("(c) first iteration: F = S sin Theta_i, S = int_0^t dt' C/A^3 int_0^t' dt'' A^3 Lambda, C = 1/I_alpha - k(1-k)/I_nu, on the Theta_i = 0 trajectory (B = 1e-7, 20001 points)")
p_("  rho_i   x'_i     S/B              s1/B (16 phases)   rel. diff")
for rho in (0.1, 0.01, 0.003):
    for xd in (-5e-6, -1e-6):
        if (1e-7, rho, xd) not in res: continue
        s = f.run(B, rho, xd, 0.0, 2e4); tt = np.linspace(0, s.t[-1], 20001); S_ = [f.st(s.sol(t), B) for t in tt]; a3 = np.array([d["a3"] for d in S_])
        inner = cumulative_trapezoid(a3*np.array([d["Lam"] for d in S_]), tt, initial=0); S = simpson(np.array([d["C"] for d in S_])/a3*inner, x=tt)
        p_("  %-6g  %-7g  %+.9e   %+.9e   %+.2e" % (rho, xd, S/B, res[(1e-7, rho, xd)], S/B/res[(1e-7, rho, xd)] - 1))
open(__file__.replace(".py", "_cikti.txt"), "w").write("\n".join(out) + "\n")
