# Paper 68: torque on the dilaton axion, charge budgets and the response to alpha_i in the transition model with a dilaton (tam68.py).
import numpy as np, sys, tam68 as m
out = []
def p_(s_=""):
    print(s_); out.append(s_); sys.stdout.flush()
AS, QQ, TAU = m.AS, m.QQ, m.TAU
def first(Bv, al0, pot, lam=1.0, **kw):
    sol = m.run(Bv, lam=lam, pot=pot, al0=al0, **kw); tc = sol.t_events[0][0]; y = sol.sol(tc); return tc, y, sol
# 1. analytic torque against the numerical derivative of the potential
p_("1. Torque: P_sigma' = -a^3 dV/dsigma against the closed forms  (G = B exp(-aS S), W0 = lam Z^2 psi^2 + A psi^p exp(-tau Z))")
p_("   rigid: -4 aS^2 x Delta Im(conj(G) W0_Z);   full: 2 aS e^K Im(conj(G) C_F),  C_F = (aS Delta - 2 + |psi|^2) W0 + psi W0_psi - 2 aS x Delta W0_Z")
rng = np.random.default_rng(68)
for k in range(3):
    qv = [0.5 + 0.1*rng.random(), rng.uniform(0, 1), 0.05*rng.random(), 0.01*rng.standard_normal(), 0.01*rng.standard_normal(), 0.01*rng.standard_normal()]; Bv = 1e-7
    S = qv[0] + 1j*qv[1]; Z = qv[2] + 1j*qv[3]; ps = qv[4] + 1j*qv[5]; D = 2*qv[0] - 4*QQ*qv[2]**2
    Gc = Bv*np.exp(-AS*S); E = m.A*np.exp(-TAU*Z); W0 = Z**2*ps**2 + ps**4*E; W0Z = 2*Z*ps**2 - TAU*ps**4*E; W0p = 2*Z**2*ps + 4*ps**3*E
    rig = -4*AS**2*qv[2]*D*np.imag(np.conj(Gc)*W0Z)
    CF = (AS*D - 2 + abs(ps)**2)*W0 + ps*W0p - 2*AS*qv[2]*D*W0Z; ful = 2*AS*np.exp(abs(ps)**2)/D*np.imag(np.conj(Gc)*CF)
    p_("   point %d: rigid %+.12e (numerical %+.12e)   full %+.12e (numerical %+.12e)" % (k, rig, -m.gradV(qv, Bv, 1.0, "rigid")[1], ful, -m.gradV(qv, Bv, 1.0, "full")[1]))
# 2. alpha_i circle and B at the first crossing
p_("")
p_("2. First boundary crossing against alpha_i and B: alpha_c - alpha_i = geometric + momentum part; J - 1 = d(alpha_c - alpha_i)/d alpha_i (central difference, h = 0.05)")
p_("   pot     B        alpha_i   t_c          Delta_c      geometric        momentum part   P_sigma,c       J - 1        energy check")
res = {}
for pot in ("rigid", "full"):
    for Bv in (1e-8, 1e-7, 1e-6):
        for k in range(8):
            al = k*np.pi/4; tc, y, sol = first(Bv, al, pot); h = 0.05
            dp = first(Bv, al + h, pot)[1]; dm = first(Bv, al - h, pot)[1]; J1 = (AS*dp[2] - AS*dm[2])/(2*h) - 1
            res[(pot, Bv, k)] = (4*AS*QQ*y[13], y[14], m.charges(y)[0], J1)
            p_("   %-6s  %.0e   %.4f   %10.4f  %.8f  %.9e  %+.6e  %+.6e  %+.3e   %+.0e" % (pot, Bv, al, tc, m.delta(y), 4*AS*QQ*y[13], y[14], m.charges(y)[0], J1, m.constraint(y, Bv, 1.0, pot)))
p_("   harmonic fit P_sigma,c = B (c_s sin alpha_i + c_c cos alpha_i) and J - 1 = B (j_s sin + j_c cos), from the eight phases; 'rest' = largest residual / amplitude")
for pot in ("rigid", "full"):
    for Bv in (1e-8, 1e-7, 1e-6):
        al = np.arange(8)*np.pi/4; M = np.c_[np.sin(al), np.cos(al), np.ones(8)]
        for name, col in (("P_sigma,c", 2), ("J - 1", 3), ("momentum part", 1)):
            v = np.array([res[(pot, Bv, k)][col] for k in range(8)]); c, *_ = np.linalg.lstsq(M, v, rcond=None); r = abs(v - M @ c).max()/np.hypot(c[0], c[1])
            p_("   %-6s  B = %.0e  %-14s /B: sin %+.6e  cos %+.6e  const %+.2e   rest %.1e" % (pot, Bv, name, c[0]/Bv, c[1]/Bv, c[2]/Bv, r))
# 3. charge budgets
p_("")
p_("3. Charge budget at t = 0 and at t = 3600 (alpha_i = pi/2): P_sigma/aS, P_u/tau, joint Q = P_sigma/aS + P_u/tau")
p_("   pot     case                     P_sigma/aS (0 -> 3600)            P_u/tau (0 -> 3600)               Q (0 -> 3600)                    change of Q")
for pot in ("rigid", "full"):
    for name, Bv, lam in (("B = 0,    lam = 1", 0.0, 1.0), ("B = 1e-7, lam = 0", 1e-7, 0.0), ("B = 1e-7, lam = 1", 1e-7, 1.0), ("B = 1e-6, lam = 0", 1e-6, 0.0)):
        sol = m.run(Bv, lam=lam, pot=pot, al0=np.pi/2, T=3600); a0, b0 = m.charges(sol.y[:, 0]); a1, b1 = m.charges(sol.y[:, -1])
        p_("   %-6s  %-20s  %+.6e -> %+.6e   %+.6e -> %+.6e   %+.8e -> %+.8e   %+.2e" % (pot, name, a0/AS, a1/AS, b0/TAU, b1/TAU, a0/AS + b0/TAU, a1/AS + b1/TAU, a1/AS + b1/TAU - a0/AS - b0/TAU))
# 4. the torque at and after the first crossing, the dilaton
p_("")
p_("4. B = 1e-7, alpha_i = pi/2: torque at the crossings and afterwards; dilaton")
p_("   pot     t             x           P_sigma        P_sigma' (= -a^3 V_sigma)   alpha - alpha_i   geometric        Delta       dilaton share of kinetic energy")
for pot in ("rigid", "full"):
    sol = m.run(1e-7, pot=pot, al0=np.pi/2, T=4e4); tcs = list(sol.t_events[0][:3]); dmin = (2*sol.y[1] - 4*QQ*sol.y[3]**2).min()
    for t in [1000.0, 2000.0, 3000.0] + tcs + [4e4]:
        y = sol.sol(t); qv, qd = y[1:7], y[7:13]; L = m.Lkf(*qv, *qd); D = m.delta(y); Dd = 2*qd[0] - 8*QQ*qv[2]*qd[2]
        p_("   %-6s  %11.4f  %+.6f  %+.6e  %+.6e   %+.8e  %+.8e  %.6f  %.2e" % (pot, t, y[3], m.charges(y)[0], -np.exp(3*y[0])*m.gradV(qv, 1e-7, 1.0, pot)[1], AS*y[2] - np.pi/2, 4*AS*QQ*y[13], D, (Dd/2)**2/D**2/L))
    p_("   %-6s  smallest Delta up to t = 4e4: %.6f ; f_alpha^2 = 2/(aS Delta)^2 changes by the factor %.4f" % (pot, dmin, (m.D0/dmin)**2))
open(__file__.replace(".py", "_cikti.txt"), "w").write("\n".join(out) + "\n")
