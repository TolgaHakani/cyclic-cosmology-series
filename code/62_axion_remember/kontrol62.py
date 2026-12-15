# Paper 62, fifth script: two checks asked for by the second reviewer.
#  1. Response over the assumed Gaussian distribution of the phase at the unstable maximum (db = 0), mobile brane phase:
#     D = Var(L/4)/Var(zeta0), rho = Corr(zeta_final, zeta0), by Gauss-Legendre quadrature on intervals that are
#     logarithmically spaced towards zero, using the reflection symmetry (L even in the perturbation at db = 0) and centred moments.
#  2. Independent brane phases in a sequence (variant A, fast travel, frozen axion, release at fixed radiation density):
#     exact derivative L_a = -eta sum_i sin(D_i)/(1 + eta cos D_i) (1 - 1/X_i); leading order L_a = -eta sum_i sin(D_i)(1 - 1/X_i);
#     expected rms over independent uniform phases, [sum_i (1 - 1/X_i)^2 / 2]^(1/2); comparison with the eight draws of dizi62.py.
import numpy as np, sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import carpisma62 as c
out = []
def p_(s=""):
    print(s); out.append(s); sys.stdout.flush()
N1 = 0.0615; NP = -N1; F0 = -2.7; SIG = np.sqrt(2.1e-9)/N1
EDGES = np.array([0, 1e-6, 1e-5, 1e-4, 1e-3, 1e-2, 0.03, 0.1, 0.2, 0.4, 0.7, 1.0, 1.5, 2.0, 3.0, 4.0, 6.0, 8.0])
def moments(var, om, eta, r, order):
    alpha0 = np.pi/2; nu0 = alpha0
    X, t_rel, dal, a_c, Eax = c.run(alpha0, nu0, eta, 2.87, om, "lin", "rho", var, r, full=True)
    gx, gw = np.polynomial.legendre.leggauss(order)
    xs = []; ws = []
    for a, b in zip(EDGES[:-1], EDGES[1:]):
        xs.append(0.5*(b-a)*gx + 0.5*(b+a)); ws.append(0.5*(b-a)*gw)
    x = np.concatenate(xs); w = np.concatenate(ws)*2*np.exp(-0.5*x*x)/np.sqrt(2*np.pi)      # even integrand: twice the half line
    L = np.array([c.run(alpha0 + xi*SIG, nu0, eta, 2.87, om, "lin", "t", var, r, t_rel) for xi in x])
    Lm = np.array([c.run(alpha0 - xi*SIG, nu0, eta, 2.87, om, "lin", "t", var, r, t_rel) for xi in x[::12]])
    asym = np.abs(Lm - L[::12]).max()
    q = 0.5*(6*F0/5)*NP**2
    EL = (w*L).sum(); Lc = L - EL
    vL = (w*Lc*Lc).sum()/16                                   # Var(L/4)
    v0 = NP**2*SIG**2 + 2*q*q*SIG**4                          # Var(zeta0), exact for a Gaussian
    cov0L = q*SIG**2*(w*Lc*(x*x-1)).sum()/4                   # Cov(zeta0, L/4): only the even part of zeta0 contributes
    vf = v0 + vL + 2*cov0L
    return X, len(x), w.sum(), asym, vL/v0, (v0 + cov0L)/np.sqrt(vf*v0), np.sqrt(vf/v0), L.max()-L.min()
p_("1. Unstable maximum (db = 0), release at a = 2.87, fixed proper time, f0 = -2.7, sigma^2 = P_dalpha; Gauss-Legendre on %d intervals up to 8 sigma" % (len(EDGES)-1))
p_("   var travel   eta      r     order  points  sum w     |L(-d)-L(d)|max    D            rho         amp       range of L")
for var, om, eta, r in (("A", 30.0, 0.0185, 0.1), ("A", 30.0, 0.1, 0.1), ("A", 30.0, 0.0185, 0.3), ("A", 30.0, 0.1, 0.3), ("A", 1.0, 0.0185, 0.1), ("B", 1.0, 0.0185, 0.1), ("B", 30.0, 0.0185, 0.1)):
    for order in (6, 12):
        X, n, sw, asym, D, rho, amp, rng = moments(var, om, eta, r, order)
        p_("   %s   %-5s  %-7g  %-4g  %2d     %3d     %.6f  %.1e            %-11.5g  %.6f    %-8.4f  %.3e" % (var, "fast" if om == 30 else "slow", eta, r, order, n, sw, asym, D, rho, amp, rng))
p_()
p_("2. Independent brane phases, variant A, fast travel, frozen axion, fixed radiation density")
p_("   a. finite coupling: max over the phase of |sin D/(1 + eta cos D)| = (1 - eta^2)^(-1/2); bound |L_a| <= eta ln X/(1 - eta^2)^(1/2)")
for eta in (0.002, 0.007, 0.02, 0.1):
    d = np.linspace(0, 2*np.pi, 200001); p_("      eta = %-6g: numerical maximum %.8f, closed form %.8f" % (eta, np.abs(np.sin(d)/(1+eta*np.cos(d))).max(), 1/np.sqrt(1-eta*eta)))
p_("   b. expected rms of L_a/eta for n equal events at fixed total X = 69.2: (n/2)^(1/2) (1 - X^(-1/n)); coherent maximum n (1 - X^(-1/n)); ln X = %.3f" % np.log(69.2))
for n in (1, 2, 4, 7, 13, 30, 100):
    f = 1 - 69.2**(-1.0/n); p_("      n = %3d: rms %.3f, coherent %.3f, large-n form ln X/(2n)^(1/2) = %.3f" % (n, np.sqrt(n/2)*f, n*f, np.log(69.2)/np.sqrt(2*n)))
p_("   c. the runs of dizi62.py (their total X differs from case to case): per-event factor from n(1 - 1/X_event) of that output")
PH = np.pi*np.arange(8)/4
for n, s, num_rms, num_max in ((1, 0.986, 0.697, 0.985), (4, 2.839, 1.036, 2.478), (7, 3.637, 0.677, 1.787), (13, 3.792, 0.499, 1.275)):
    cf = s/n; Xe = 1/(1-cf); rows = []
    if n == 1: pred = cf*np.sqrt(np.mean(np.sin(PH)**2)); pmax = cf
    else:
        vals = []
        for seed in range(1, 9):
            rng = np.random.default_rng(seed); u = rng.uniform(0, 2*np.pi, n); u[0] = 0.0
            vals.append([cf*np.sin(db + u).sum() for db in PH])
        vals = np.array(vals); pred = np.sqrt((vals**2).mean()); pmax = np.abs(vals).max()
    p_("      n = %2d, X_event = %.3f, X_total = %.1f: expectation %.3f; sum rule with the eight drawn phase sets: rms %.3f, max %.3f; integration (dizi62): rms %.3f, max %.3f" % (n, Xe, Xe**n, np.sqrt(n/2)*cf, pred, pmax, num_rms, num_max))
open(__file__.replace(".py", "_cikti.txt"), "w").write("\n".join(out) + "\n")
