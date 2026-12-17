# Paper 69: does the momentum of the dilaton axion pass through the instantaneous locked value p*(t)?
# All eighteen stage-B runs (lam = 0, B = 1e-7, nu'_i = 1e-8) are searched for zeros of p_alpha(t) - p*(t) (20001 points, then brentq).
# A zero is an instant at which Theta' = 0; it is not locking unless the momentum then follows p*(t).
import numpy as np, sys, aktarim69_fn as f
from scipy.optimize import brentq
out = []
def p_(s=""):
    print(s); out.append(s); sys.stdout.flush()
p_("  rho_i   x'_i     Theta_i  end  t_end       zeros of p_alpha - p*                 eps_lock at the end   max over the run of |p_alpha - p*|/|Q| after the last zero")
for Th in (np.pi, np.pi/2):
    for rho in (0.1, 0.01, 0.003):
        for xd in (0.0, -1e-6, -5e-6):
            s = f.run(rho, xd, Th, 1e-8); te = s.t[-1]; g = lambda t: (lambda d: d["pa"] - d["ps"])(f.st(s.sol(t)))
            tt = np.concatenate([[0], np.geomspace(1e-3, te, 20000)]); v = np.array([g(t) for t in tt]); z = []
            for i in np.where(np.sign(v[1:])*np.sign(v[:-1]) < 0)[0]: z.append(brentq(g, tt[i], tt[i+1], xtol=1e-9, rtol=1e-13))
            e = f.st(s.y[:, -1]); Q = e["QA"]; after = np.abs(v[tt > (z[-1] if z else 0)]).max()/abs(Q)
            p_("  %-6g  %-7g  %.4f   %s   %10.2f  %-36s  %.4e            %.4e" % (rho, xd, Th, "c" if len(s.t_events[0]) else "T", te,
               "; ".join("%.5f" % t for t in z) if z else "none", abs(e["pa"] - e["ps"])/abs(Q), after))
open(__file__.replace(".py", "_cikti.txt"), "w").write("\n".join(out) + "\n")
