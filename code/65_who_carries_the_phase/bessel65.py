# Paper 65: relaxation of the relative phase towards the minimum Delta = pi while the brane is held (variant A, W = 1),
# compared with the radiation-era solution of x'' + 3 H x' + kappa x = 0, x = Delta - pi, H = 1/(2t):
#     x(t) = x_0 2^(1/4) Gamma(5/4) (sqrt(kappa) t)^(-1/4) J_{1/4}(sqrt(kappa) t),     t = sqrt(3) a^2/2,
# whose envelope for sqrt(kappa) t >> 1 is x_0 2^(1/4) Gamma(5/4) sqrt(2/pi) (sqrt(kappa) t)^(-3/4), i.e. kappa^(-3/8) a^(-3/2).
# The reservoir (V = 1) is 1.6e-7 of the radiation density at a = 0.02 and equal to it at a = 1, so the formula is an
# early-time statement; the table shows where it stops holding.
import numpy as np, sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from scipy.integrate import solve_ivp
from scipy.special import jv, gamma
import olay65 as o
out = []
def p_(s=""):
    print(s); out.append(s); sys.stdout.flush()
if __name__ == "__main__":
    eta, x0 = 0.0185, 1e-3; AS = (0.05, 0.1, 0.2, 0.3, 0.5, 0.7, 1.0, 1.5, 2.0, 2.87)
    p_("Held brane, variant A, eta = 0.0185, x_0 = 1e-3: x/x_0 from the integration and from the radiation-era Bessel solution; envelope = large-argument amplitude")
    for r in (0.3, 0.1, 0.03):
        s = o.sfac(r); kap = o.kappa(eta, r); mu = 1/900.0
        f = lambda t, u: o.rhs(u, True, eta, mu, "A", s)
        evs = []
        for a in AS:
            e = (lambda aa: (lambda t, u: u[0] - np.log(aa)))(a); evs.append(e)
        stop = lambda t, u: u[0] - np.log(3.0); stop.terminal = True
        sol = solve_ivp(f, [0, 1e4], [np.log(o.AI), 1.0, 0.0, np.pi + x0, 0.0], events=evs + [stop], method="DOP853", rtol=1e-12, atol=1e-16, t_eval=[])
        p_("   r = %g, kappa = %.3f" % (r, kap))
        p_("      a       sqrt(kappa) t   x/x_0 numeric    x/x_0 Bessel     envelope      radiation share")
        for a, ye in zip(AS, sol.y_events):
            t = np.sqrt(3)*a*a/2; z = np.sqrt(kap)*t; b = 2**0.25*gamma(1.25)*z**-0.25*jv(0.25, z); env = 2**0.25*gamma(1.25)*np.sqrt(2/np.pi)*z**-0.75
            p_("      %-5g   %9.4f       %+.6f        %+.6f        %.6f      %.4f" % (a, z, (ye[0][3]-np.pi)/x0, b, env, a**-4/(a**-4 + 1 + eta*np.cos(ye[0][3]))))
    open(__file__.replace(".py", "_cikti.txt"), "w").write("\n".join(out) + "\n")
