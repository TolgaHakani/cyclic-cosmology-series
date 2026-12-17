# Paper 69: long runs from rest (Theta_i = pi, nu'_i = 1e-8, lam = 0, B = 1e-7, full potential). The stage-B runs from rest stop at
# t = 1e5, far below a Hubble time; here the same initial data are followed over about two e-folds (no event; x stays positive).
# The brane modulus runs to large x, where the effective theory is not trusted; what is read off is the momentum frozen once the
# interference potential has switched off. The double integral of aktarim69.py is evaluated over the whole run for comparison.
import numpy as np, sys, tam68 as m, aktarim69_fn as f
out = []
def p_(s=""):
    print(s); out.append(s); sys.stdout.flush()
from scipy.integrate import solve_ivp, cumulative_trapezoid, trapezoid
from scipy.optimize import brentq
p_("Long runs from rest: Theta_i = pi, nu'_i = 1e-8; N = ln A (e-folds); H from the constraint")
for rho, T in ((0.1, 3e8), (0.01, 3e9), (0.003, 1e10)):
    q0 = [0.5 + 2*m.QQ*25e-6, np.pi/m.AS, 5e-3, 0.0, rho, 0.0]; ud = 1e-8/m.TAU; qd0 = [0.0, 4*m.QQ*5e-3*ud, 0.0, ud, 0.0, 0.0]
    y0 = [0.0] + q0 + qd0 + [0.0, 0.0, m.Lkf(*q0, *qd0) + m.V(q0, f.Bv, 0.0, "full")]
    ts = np.concatenate([[0], np.geomspace(1e5, T, 13)])
    s = solve_ivp(lambda t, y: m.rhs(t, y, f.Bv, 0.0, "full"), [0, T], y0, method="DOP853", rtol=1e-11, atol=1e-22, t_eval=ts, dense_output=True)
    p_("  rho_i = %g   (status %d, %d evaluations of the right-hand side)" % (rho, s.status, s.nfev))
    p_("     t           N        x           |psi|       Theta-pi      m_Theta/H    p*/Q       p_alpha/Q      Q_A/Q_A(0)-1  Q_B/Q_B(0)-1")
    Q0 = f.st(s.y[:, 0])["QA"]; QB0 = f.st(s.y[:, 0])["QB"]
    for i in range(s.t.size):
        y = s.y[:, i]; d = f.st(y); H = np.sqrt((m.Lkf(*y[1:7], *y[7:13]) + m.V(y[1:7], f.Bv, 0.0, "full"))/3)
        Th = m.AS*y[2] - m.TAU*y[4] + m.P*np.arctan2(y[6], y[5])
        p_("     %.3e  %7.3f  %.6f   %.6f   %+.3e   %9.3e   %.5f   %+.5e   %+.1e      %+.1e" % (s.t[i], y[0], y[3], np.hypot(y[5], y[6]), Th - np.pi, np.sqrt(max(d["mT2"], 0))/H, d["ps"]/d["QA"], d["pa"]/Q0, d["QA"]/Q0 - 1, d["QB"]/QB0 - 1))
    for xs in (0.04, 0.05):                                        # the momenta on surfaces of fixed x, before the large excursion of the modulus
        tx = brentq(lambda t: s.sol(t)[3] - xs, 0.0, T); d = f.st(s.sol(tx)); p_("     at x = %.2f (t = %.4e): p_alpha/Q = %.9f ;  p*/Q = %.5f" % (xs, tx, d["pa"]/Q0, d["ps"]/d["QA"]))
    p_("     frozen p_alpha/Q (at x = 0.05) relative to the initial locked share: %.4f %%" % (100*d["pa"]/Q0/(f.st(s.y[:, 0])["ps"]/Q0)))
    tt = np.concatenate([[0], np.geomspace(1e2, T, 40000)]); S = [f.st(s.sol(t)) for t in tt]; a3 = np.array([d["a3"] for d in S])
    inner = cumulative_trapezoid(np.array([(1 - d["k"])/d["In"] for d in S])/a3, tt, initial=0); I2 = trapezoid(a3*np.array([d["Lam"] for d in S])*inner, tt)
    p_("     double integral over the whole run: %.5e ;  full p_alpha/Q at the end: %.5e ;  ratio %.4f" % (I2, f.st(s.y[:, -1])["pa"]/Q0, I2/(f.st(s.y[:, -1])["pa"]/Q0)))
open(__file__.replace(".py", "_cikti.txt"), "w").write("\n".join(out) + "\n")
