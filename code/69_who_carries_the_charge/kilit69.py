# Paper 69, stage A: two shift symmetries, the inertia matrix and the locked share (angles only, radial fields fixed).
# Angles: alpha = a sigma (dilaton axion), nu = tau u (five-brane axion), vartheta = p arg(psi). With lam = 0 the potential depends
# on Theta = alpha - nu + vartheta only. Angular kinetic term (per unit A^3):
#     L = (1/2) [ I_a (alpha' - k nu')^2 + I_n nu'^2 + I_t vartheta'^2 ],  k = 4 a q x/tau,
#     I_a = 2/(a Delta)^2, I_n = 4 q/(Delta tau^2), I_t = 2 |psi|^2/p^2.
# Momenta p_alpha = I_a (alpha' - k nu'), p_nu = I_n nu' - k p_alpha, p_theta = I_t vartheta';  Q_A = p_alpha + p_nu, Q_B = p_theta + p_nu.
# Exact relation:  Theta' = D (p_alpha - p*),  D = 1/I_a + (1-k)^2/I_n + 1/I_t,
#     p* = [(1-k) Q_A/I_n + (Q_A - Q_B)/I_t]/D        (the locked value of p_alpha).
import sympy as sp, numpy as np, sys
from scipy.integrate import solve_ivp
out = []
def p_(s=""):
    print(s); out.append(s); sys.stdout.flush()
QA, QB, Ia, In, It, k, pa = sp.symbols("Q_A Q_B I_a I_n I_t k p_alpha")
nud = (QA - (1 - k)*pa)/In; ald = pa/Ia + k*nud; thd = (QB - QA + pa)/It
D = 1/Ia + (1 - k)**2/In + 1/It; ps = ((1 - k)*QA/In + (QA - QB)/It)/D
p_("1. symbolic check of  Theta' = D (p_alpha - p*):  residual = %s" % sp.simplify(ald - nud + thd - D*(pa - ps)))
Er = (pa**2/Ia + ((QA - pa) + k*pa)**2/In + (QB - QA + pa)**2/It)/2      # A^3 times the rotational energy at fixed charges
p_("   energy at fixed charges: E - E(p*) - (D/2)(p_alpha - p*)^2 = %s" % sp.simplify(Er - Er.subs(pa, ps) - D*(pa - ps)**2/2))
p_("   k = 0, locked velocities: alpha' = %s" % sp.factor((ps/Ia).subs(k, 0)))
p_("   Q_A = Q_B = Q: p*/Q = %s" % sp.simplify((ps/QA).subs(QB, QA)))
p_("   half transfer at k = 0: I_t = %s" % sp.solve(sp.Eq((ps/QA).subs({QB: QA, k: 0}), sp.Rational(1, 2)), It))
def share(Iav, Inv, Itv, kv): return float((ps/QA).subs({QB: QA, Ia: Iav, In: Inv, It: Itv, k: kv}))
f2 = 1/18; r2 = 0.015**2
# 2. friction acting on Theta only (conserves both charges): the locked share is reached.
#    Here the force is -mu sin(Theta), so the minimum is at Theta = 0 (the angle is shifted by pi with respect to part 3 and the paper).
def damped(Iav, Inv, Itv, kv, mu=1e-4, gam=3e-5, T=400):
    def rhs(t, y):
        al, nu, th, pa_, pn, pt = y; nd = (pn + kv*pa_)/Inv; ad = pa_/Iav + kv*nd; td = pt/Itv
        F = -mu*np.sin(al - nu + th) - gam*(ad - nd + td); return [ad, nd, td, F, -F, F]
    pn0 = Inv*1.0; s = solve_ivp(rhs, [0, T], [0.3, 0, 0, 0.0, pn0, 0.0], method="Radau", rtol=1e-9, atol=1e-15); return s.y[3, -1]/pn0
p_("")
p_("2. Friction on the relative angle only (both charges conserved), brane momentum only at the start: p_alpha/Q at late time against p*/Q")
p_("   |psi|      k       I_t/I_n      numerical     locked share")
for rho, kv in ((0.1, 0.0), (0.01, 0.0), (0.003, 0.0), (0.0003, 0.0), (0.1, 0.3), (0.01, 0.3)):
    Itv = 2*rho**2/16; p_("   %-8g  %.1f   %10.3e   %.6f      %.6f" % (rho, kv, Itv/(r2*f2), damped(f2, r2*f2, Itv, kv), share(f2, r2*f2, Itv, kv)))
p_("   half transfer: |psi| = p/(tau sqrt(1 - r^2)) = %.9f  (canonical Z, r = 0.015)" % (4/(400*np.sqrt(1 - r2))))
# 3. Hubble friction alone (de Sitter, fixed inertias): Theta relaxes, the comoving momentum difference does not
def hubble(Iav, Inv, Itv, H, mu, T):
    Dv = 1/Iav + 1/Inv + 1/Itv; Q = 1e-9; pst = (Q/Inv)/Dv
    def rhs(t, y):                       # y = (Theta - pi, p_alpha); A = exp(H t); Theta' = D (p_alpha - p*)/A^3; p_alpha' = -A^3 mu sin(Theta - pi)
        A3 = np.exp(3*H*t); return [Dv*(y[1] - pst)/A3, -A3*mu*np.sin(y[0])]
    s = solve_ivp(rhs, [0, T], [0.0, 0.0], method="DOP853", rtol=1e-11, atol=1e-24, dense_output=True); return s, pst, np.sqrt(mu*Dv), Q
p_("")
p_("3. Hubble friction alone (A = exp(H t), fixed inertias, |psi| = 0.1, k = 0, a small charge in the brane momentum at the start, Theta_i = pi)")
s, pst, mT, Q = hubble(f2, r2*f2, 2*0.1**2/16, 1e-3, 1e-9, 4000.0)
p_("   m_Theta/H = %.2f ;  p*/Q = %.5f" % (mT/1e-3, pst/Q))
p_("   t        A        max|Theta - pi| in the window    max|p_alpha - p*|/Q in the window   times A^(3/2)        divided by A^(3/2)")
for t0 in (500, 1000, 2000, 3000, 3900):
    tt = np.linspace(t0 - 100, t0 + 100, 4001); y = s.sol(tt); A = np.exp(1e-3*t0); d = abs(y[0]).max(); e = abs(y[1] - pst).max()/Q
    p_("   %5d  %8.3f   %.4e                      %.4e                        %.4e        %.4e" % (t0, A, d, e, d*A**1.5, e/A**1.5))
open(__file__.replace(".py", "_cikti.txt"), "w").write("\n".join(out) + "\n")
