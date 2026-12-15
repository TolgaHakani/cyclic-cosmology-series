# -*- coding: utf-8 -*-
# isaret60f.py -- the two readings side by side through the tests of Paper 52 (S1-S6)
#
# A (series): exponents (n,m) at angle theta, eps(theta) > 3 fixed by n_s, scaling solution, eps constant.
# B (critical circle): n^2 + m^2/3 = 3 exactly, amplitude runs: eps - 3 = delta(N) = 1/(1/delta_exit + N_k/2), N_k = k e-folds after the exit;
#    rates are those of the aligned solution: dln s = 2 n sqrt(eps/3)/(eps-1), dln t = (2m/3) sqrt(eps/3)/(eps-1) per k e-fold.
# The tests and constants are those of sinama52.py (Paper 52); the conversion inputs are interpolated in theta as there.
import numpy as np
from scipy.optimize import brentq
out = []
def p_(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); out.append(s)
NS = 0.9682; Pz = 2.1e-9; T0 = 2.348e-13; H0 = 1.437e-42; MP = 2.435e18; gst = 106.75; gs0 = 3.91; M11 = 4e16; Aw = 3.0
def Ntop(T): return np.log(T0*T*np.sqrt(np.pi**2*gst/90)/(MP*H0)) + np.log((gs0/gst)**(1/3))
def T_of_H(H): return (90*(H*MP)**2*MP**2/(np.pi**2*gst))**0.25
D = {27.0: {0.01: (0.01549, 5.89, 0.114, 0.011), 0.03: (0.05564, 3.39, 0.315, -0.098)},
     28.9: {0.01: (0.01706, 6.20, 0.124, 0.004), 0.03: (0.06153, 3.36, 0.334, -0.110)}}
def conv(thd, beta):
    a, b = D[27.0][beta], D[28.9][beta]; w = (thd - 27.0)/1.9
    return tuple(x + (y - x)*w for x, y in zip(a, b))
def ns_fix(eps, n):   p = (1 - 2*n)/(eps - 1);                  return 4 - abs(2*p - 1)
def ns_run(eps, n):   p = (1 - 2*n*np.sqrt(eps/3))/(eps - 1);   return 4 - abs(2*p - 1)

def rates(reading, n, m, eps_exit):
    """returns functions of dN (k e-folds from exit to the wall): integrals of q, gL and eps/(eps-1)"""
    if reading == "A":
        eps = eps_exit; q = (eps - 2*n)/(eps - 1); gL = (2/3)*(n - m)/(eps - 1); e = eps/(eps - 1)
        return (lambda dN: q*dN), (lambda dN: gL*dN), (lambda dN: e*dN), (lambda dN: eps - 3)
    d0 = eps_exit - 3
    def integ(f, dN):
        x = np.linspace(0, dN, 2001); eps = 3 + 1/(1/d0 + x/2); y = f(eps); return float(np.sum((y[1:]+y[:-1])/2*np.diff(x)))
    Iq = lambda dN: integ(lambda eps: (ns_run(eps, n) - 1)/2, dN)
    Ig = lambda dN: integ(lambda eps: (2/3)*(n - m)*np.sqrt(eps/3)/(eps - 1), dN)
    Ie = lambda dN: integ(lambda eps: eps/(eps - 1), dN)
    return Iq, Ig, Ie, (lambda dN: 1/(1/d0 + dN/2))

def tests(reading, n, m, eps_exit, beta, Lr):
    thd = np.degrees(np.arctan(m/(np.sqrt(3)*n))); n1, fnl, win, kap = conv(thd, beta)
    Iq, Ig, Ie, dwall = rates(reading, n, m, eps_exit)
    def parts(lnT):
        T = np.exp(lnT); Nt = Ntop(T)
        dN = brentq(lambda x: x + Ig(x) - (Nt - np.log(Lr)), 1.0, 200.0); Nd = Nt - dN
        epsw = 3 + dwall(dN)
        Hd = np.sqrt(Pz)*2*np.pi/(n1*Aw*np.sqrt(2)*(epsw - 1)*np.exp(-Iq(dN))); return dN, Nd, Hd, Hd*np.exp(1.5*Nd)
    lnT = brentq(lambda x: x - np.log(T_of_H(parts(x)[3])), np.log(1e3), np.log(1e40))
    dN, Nd, Hd, Huv = parts(lnT)
    Hk = Hd*np.exp(-Ie(dN)); s2 = Hk < 1.8e-4
    lw = Lr*np.exp(Ig(dN)); need = Hd*MP*lw; s4 = need < M11
    gw = (2/np.pi**2)*Huv**2; s5 = (Huv <= 0.1) and (gw < 0.05)
    drift = np.exp(abs(kap)*Nd); s6 = (-11.1 < fnl < 9.3) and drift <= 2
    return dict(thd=thd, dN=dN, Nd=Nd, Hd=Hd, Hk=Hk, need=need, Huv=Huv, gw=gw, drift=drift, s2=s2, s4=s4, s5=s5, s6=s6,
                ok=s2 and s4 and s5 and s6, dwall=dwall(dN))

hdr = "%-34s %-7s %-7s %-8s %-5s %-3s  %-6s %-5s %-9s %-13s %-9s %-9s %-5s %s"
p_(hdr % ("reading", "n", "m", "eps-3", "beta", "L", "dN_k", "N_d", "H_wall", "S4 need[GeV]", "H_UV", "Om_GW", "drift", "result"))
def line(lab, n, m, eps, beta, Lr, r):
    p_(hdr % (lab, "%.4f" % n, "%.4f" % m, "%.4f" % (eps-3), "%.2f" % beta, "%d" % Lr, "%.1f" % r["dN"], "%.2f" % r["Nd"], "%.2e" % r["Hd"],
              "%.2e %s" % (r["need"], "ok" if r["s4"] else "x"), "%.2e" % r["Huv"], "%.1e %s" % (r["gw"], "ok" if r["s5"] else "x"),
              "%.2f" % r["drift"], "PASS" if r["ok"] else "fail"))
# A: the corners of Paper 52
for thd in (28.7, 28.9):
    th = np.radians(thd); eps = brentq(lambda e: 4 - abs(2*(1 - 2*np.sqrt(e)*np.cos(th))/(e - 1) - 1) - NS, 3 + 1e-9, 4.5)
    n = np.sqrt(eps)*np.cos(th); m = np.sqrt(3)*n*np.tan(th)
    for beta, Lr in ((0.03, 10), (0.03, 30), (0.01, 10)):
        line("A  theta=%.1f (series)" % thd, n, m, eps, beta, Lr, tests("A", n, m, eps, beta, Lr))
# B: critical circle, n fixed by n_s at the exit for the given delta_exit
res = []
for d0 in (0.002, 0.005, 0.01, 0.02, 0.03, 0.05):
    eps = 3 + d0; n = brentq(lambda x: ns_run(eps, x) - NS, 1.45, 1.6); m = np.sqrt(3*(3 - n*n))
    for beta, Lr in ((0.03, 10), (0.03, 30), (0.01, 10)):
        r = tests("B", n, m, eps, beta, Lr); res.append((d0, beta, Lr, r))
        line("B  circle, delta_exit=%.3f" % d0, n, m, eps, beta, Lr, r)
p_("")
p_("B, what delta_exit means: k e-folds of aligned contraction before the exit, N_pre ~ 2/delta_exit at most (near-critical estimate, depends on the starting amplitude); running alpha_s = -delta^2/4")
for d0 in (0.002, 0.005, 0.01, 0.02, 0.03, 0.05):
    r = [x for x in res if x[0] == d0 and x[1] == 0.03 and x[2] == 10][0][3]
    p_("   delta_exit = %.3f: N_pre ~< %5.0f   alpha_s = %+.1e   eps-3 at the wall = %.4f   theta = %.2f deg" % (d0, 2/d0, -d0*d0/4, r["dwall"], r["thd"]))
p_("B passes for (beta=0.03, L=10) at delta_exit:", [x[0] for x in res if x[1] == 0.03 and x[2] == 10 and x[3]["ok"]])
open(__file__.replace(".py", "_cikti.txt"), "w", encoding="utf-8").write("\n".join(out) + "\n")
