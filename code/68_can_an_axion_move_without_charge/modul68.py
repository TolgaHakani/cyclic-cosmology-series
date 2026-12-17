# Paper 68: the local relative modulation along the trajectory up to the first crossing (B = 1e-6, alpha_i = pi/2):
#   eta_loc(t) = amplitude of the sigma-dependent interference term of V / V(B = 0), fields held at their values on the trajectory,
# with the closed forms of the torque section; and the composition of the potential at the initial point.
import numpy as np, sys, tam68 as m
out = []
def p_(s_=""):
    print(s_); out.append(s_); sys.stdout.flush()
Bv = 1e-6
def amp(y, pot):
    s, sg, x, u, pr, pi_ = y[1:7]; S = s + 1j*sg; Z = x + 1j*u; ps = pr + 1j*pi_; D = 2*s - 4*m.QQ*x*x
    E = m.A*np.exp(-m.TAU*Z); W0 = Z**2*ps**2 + ps**4*E; W0Z = 2*Z*ps**2 - m.TAU*ps**4*E; W0p = 2*Z**2*ps + 4*ps**3*E; G = Bv*np.exp(-m.AS*S)
    if pot == "rigid": return 4*m.AS*x*D*abs(G)*abs(W0Z)                                   # 2 m a b |G| |W0_Z|, m b = 2 x Delta
    CF = (m.AS*D - 2 + abs(ps)**2)*W0 + ps*W0p - 2*m.AS*x*D*W0Z; return 2*np.exp(abs(ps)**2)/D*abs(G)*abs(CF)
p_("1. eta_loc along the trajectory, B = 1e-6, alpha_i = pi/2 (20001 points up to the first crossing)")
p_("   pot     t          V(B=0)        interference amplitude   eta_loc")
for pot in ("rigid", "full"):
    sol = m.run(Bv, pot=pot, al0=np.pi/2); tc = sol.t_events[0][0]; ts = np.linspace(0, tc, 20001); best = (0, 0)
    for t in ts:
        y = sol.sol(t); V0 = m.V(y[1:7], 0.0, 1.0, pot); e = abs(amp(y, pot))/V0 if V0 > 0 else np.nan
        if e > best[0]: best = (e, t)
    for t in (0.0, 1000.0, 2000.0, 3000.0, best[1], tc):
        y = sol.sol(t); V0 = m.V(y[1:7], 0.0, 1.0, pot); p_("   %-6s  %9.3f  %.4e    %.4e               %.4e" % (pot, t, V0, amp(y, pot), amp(y, pot)/V0))
    p_("   %-6s  largest eta_loc on the grid: %.5f at t = %.2f" % (pot, best[0], best[1]))
p_("")
Z = 0.074 - 0.004j; ps = 0.003j; E = m.A*np.exp(-m.TAU*Z); W0Z = 2*Z*ps**2 - m.TAU*ps**4*E; W0p = 2*Z**2*ps + 4*ps**3*E
q0 = [0.5 + 2*m.QQ*0.074**2, 0.0, 0.074, -0.004, 0.0, 0.003]
p_("2. Initial point: |W0_psi|^2 = %.9e, |W0_Z|^2 = %.6e, V_rig(B=0) = %.9e, share of |W0_psi|^2: %.6f" % (abs(W0p)**2, abs(W0Z)**2, m.V(q0, 0, 1, "rigid"), abs(W0p)**2/m.V(q0, 0, 1, "rigid")))
open(__file__.replace(".py", "_cikti.txt"), "w").write("\n".join(out) + "\n")
