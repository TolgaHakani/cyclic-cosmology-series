# Paper 68, first estimate: geometric displacement of the dilaton axion by the five-brane modulus (dilaton frozen).
# K = -ln[S + Sbar - q (Z + Zbar)^2] gives  L_kin = (Delta'/2)^2/Delta^2 + (sigma' - 4 q x u')^2/Delta^2 + (2q/Delta)(x'^2 + u'^2),
# Delta = 2 s - 4 q x^2, S = s + i sigma, Z = x + i u.  If V does not depend on sigma, P_sigma = 2 a^3 (sigma' - 4 q x u')/Delta^2
# is conserved; with P_sigma = 0:  sigma' = 4 q x u',  so  Delta sigma = 4 q int x du.
# Zeroth order (dilaton frozen, BBO trajectory of Paper 66): int x du up to the first boundary crossing and later.
import numpy as np, sys
sys.path.insert(0, __import__("os").path.dirname(__import__("os").path.abspath(__file__)))
import gecis66 as g
from scipy.integrate import solve_ivp
def rhs(t, s):
    d = g.rhs(t, s[:11], 0.0); return list(d) + [s[1]*s[7]]          # d/dt int x du = x u'
ev = lambda t, s: s[1]; ev.terminal = False; ev.direction = -1
s0 = [0.0, 7.4e-2, -4e-3, 0.0, 3e-3, 0.0, -3.9e-7, -5.7e-7, 7.9e-6, -6.2e-6, 0.0, 0.0]
sol = solve_ivp(rhs, [0, 3e5], s0, method="DOP853", rtol=1e-11, atol=1e-18, events=ev, dense_output=True)
print("first crossings of x = 0 (downwards): t =", sol.t_events[0][:4])
out = []
for t in list(sol.t_events[0][:3]) + [1e4, 3e4, 1e5, 3e5]:
    s = sol.sol(t); I = s[11]
    print("  t = %10.3f  x = %+.5f  u = %+.5e  int x du = %+.6e   Delta alpha = 12 int x du = %+.5e  (f_alpha^2 = 1/18, canonical Z)" % (t, s[1], s[2], I, 12*I))
