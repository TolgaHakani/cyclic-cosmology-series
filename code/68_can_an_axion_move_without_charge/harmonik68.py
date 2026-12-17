# Paper 68: first harmonics of the displacement at the first boundary crossing, from 16 initial phases (no finite difference):
#   alpha_c - alpha_i = D0 + B (d_s sin alpha_i + d_c cos alpha_i) + O(B^2),   J_c - 1 = B (d_s cos alpha_i - d_c sin alpha_i),
# split into the geometric part 4 aS q int x du and the part carried by the momentum, (aS/2) int Delta^2 P_sigma/a^3 dt;
# and the size of the phase-dependent term of the potential at the initial point.
import numpy as np, sys, tam68 as m
out = []
def p_(s_=""):
    print(s_); out.append(s_); sys.stdout.flush()
N = 16; al = np.arange(N)*2*np.pi/N
def harm(v):
    return 2*np.mean(v*np.sin(al)), 2*np.mean(v*np.cos(al)), np.mean(v), np.hypot(2*np.mean(v*np.sin(2*al)), 2*np.mean(v*np.cos(2*al)))
p_("1. First harmonics at the first crossing (16 phases); columns: coefficient of sin alpha_i, of cos alpha_i (both divided by B), mean, second-harmonic amplitude / B")
p_("   pot     B       quantity          sin/B            cos/B            mean               2nd/B")
for pot in ("rigid", "full"):
    for Bv in (1e-7, 1e-6):
        R = []
        for a_ in al:
            sol = m.run(Bv, pot=pot, al0=a_); y = sol.sol(sol.t_events[0][0]); R.append((m.AS*y[2] - a_, 4*m.AS*m.QQ*y[13], y[14], m.charges(y)[0]))
        R = np.array(R)
        for name, k in (("total", 0), ("geometric", 1), ("momentum part", 2), ("P_sigma,c", 3)):
            s_, c_, mean, h2 = harm(R[:, k]); p_("   %-6s  %.0e   %-14s  %+.8e  %+.8e  %+.10e  %.2e" % (pot, Bv, name, s_/Bv, c_/Bv, mean, h2/Bv))
        s_, c_, _, _ = harm(R[:, 0]); p_("   %-6s  %.0e   J_c - 1 = B (%+.5f cos alpha_i %+.5f sin alpha_i),  amplitude %.4f B" % (pot, Bv, s_/Bv, -c_/Bv, np.hypot(s_, c_)/Bv))
p_("")
p_("2. Initial point of Paper 66, B = 1e-6: superpotential terms and the phase-dependent interference term of the potential")
Bv = 1e-6; s0 = 0.5 + 2*m.QQ*0.074**2; Z = 0.074 - 0.004j; ps = 0.003j; S = s0
E = m.A*np.exp(-m.TAU*Z); W0 = Z**2*ps**2 + ps**4*E; W0Z = 2*Z*ps**2 - m.TAU*ps**4*E; W0p = 2*Z**2*ps + 4*ps**3*E; Gc = Bv*np.exp(-m.AS*S); D = 1.0
CF = (m.AS*D - 2 + abs(ps)**2)*W0 + ps*W0p - 2*m.AS*0.074*D*W0Z
q0 = [s0, 0.0, 0.074, -0.004, 0.0, 0.003]
p_("   |W0| = %.5e   |B exp(-aS S)| = %.5e   ratio %.5f" % (abs(W0), abs(Gc), abs(Gc)/abs(W0)))
for pot, amp in (("rigid", 2*m.AS*(D/(2*m.QQ))*(4*m.QQ*0.074)*abs(Gc)*abs(W0Z)), ("full", 2*np.exp(abs(ps)**2)/D*abs(Gc)*abs(CF))):
    Vs = [m.V([s0, a_/m.AS, 0.074, -0.004, 0.0, 0.003], Bv, 1.0, pot) for a_ in np.linspace(0, 2*np.pi, 721)]
    p_("   %-6s amplitude of the interference term / V(B = 0): closed form %.5e ; from the potential on the circle, (max - min)/(2 V(B=0)) = %.5e" % (pot, amp/m.V(q0, 0.0, 1.0, pot), (max(Vs) - min(Vs))/(2*m.V(q0, 0.0, 1.0, pot))))
open(__file__.replace(".py", "_cikti.txt"), "w").write("\n".join(out) + "\n")
