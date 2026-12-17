# Paper 68: the joint shift  delta sigma = eps/aS, delta u = eps/tau  multiplies W = A psi^p exp(-tau Z) + B exp(-aS S) by a phase.
# With lam = 0 the joint charge Q = P_sigma/aS + P_u/tau is conserved while the two momenta change; lam = 1 breaks it.
# Initial data near the instanton branch, where the two exponentials are comparable: x = 0.005, u = -0.004, psi = 0.1 i, at rest.
import numpy as np, sys, tam68 as m
out = []
def p_(s_=""):
    print(s_); out.append(s_); sys.stdout.flush()
init = (5e-3, -4e-3, 0.0, 0.1, 0.0, 0.0, 0.0, 0.0); Bv = 1e-7
Z = 5e-3 - 4e-3j; p_("|A psi^4 exp(-tau Z)| = %.3e ;  |B exp(-aS S)| = %.3e" % (abs(m.A*0.1**4*np.exp(-m.TAU*Z)), Bv*np.exp(-m.AS*(0.5 + 2*m.QQ*25e-6))))
p_("  pot     lam   t        P_sigma/aS      P_u/tau         Q               Q - Q(0)      x          |psi|     Delta")
for pot in ("rigid", "full"):
    for lam in (0.0, 1.0):
        sol = m.run(Bv, lam=lam, pot=pot, al0=np.pi/2, T=3000, init=init); Q0 = None
        for t in (0, 300, 1000, 3000):
            y = sol.sol(t); a, b = m.charges(y); Q = a/m.AS + b/m.TAU; Q0 = Q if Q0 is None else Q0
            p_("  %-6s  %.0f   %6.0f  %+.6e  %+.6e  %+.6e  %+.2e   %+.5f  %.5f  %.6f" % (pot, lam, t, a/m.AS, b/m.TAU, Q, Q - Q0, y[3], np.hypot(y[5], y[6]), m.delta(y)))
open(__file__.replace(".py", "_cikti.txt"), "w").write("\n".join(out) + "\n")
