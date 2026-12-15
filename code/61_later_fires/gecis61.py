# -*- coding: utf-8 -*-
# gecis61.py -- does the primordial curvature survive the rekindlings of H45?  Numbers behind the assessment.
import numpy as np
from scipy.optimize import brentq
out = []
def p_(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); out.append(s)

# 1. sufficient (not necessary) dilution target for the surviving fraction F of the first fire, from the cold-mirror bound of Paper 45 (Delta N_eff <= C_h x energy ratio, bound 0.107)
p_("1. F = 1/prod(X); for equal heating in the first fire (R = 1, an assumption) mirror/visible = F after the rekindlings; sufficient, not necessary, targets:")
for lab, Ch in (("Standard-Model copy", 7.40), ("single massless photon", 4.40)):
    F = 0.107/Ch; p_("   %-24s C_h = %.2f  ->  F_suff = %.4f,  X_suff = %.2f,  extra expansion (1/4) ln X >= %.2f e-folds" % (lab, Ch, F, 1/F, 0.25*np.log(1/F)))
p_("   confined pure-gauge mirror: no light degrees of freedom, no bound on F")

# 2. transfer formulas of the draft, checked at second order by finite differences
def zvis(z0, F, b): return 0.25*np.log(F*np.exp(4*z0) + (1-F)*np.exp(4*b*z0))
p_("2. zeta_vis = T zeta0 + 2 V zeta0^2: finite-difference check")
for F, b in ((0.1, 0.0), (0.01, 0.0), (0.01, 0.5), (0.01, 1.0), (0.0145, 0.97)):
    h = 1e-3; T = (zvis(h, F, b) - zvis(-h, F, b))/(2*h); V2 = (zvis(h, F, b) + zvis(-h, F, b))/h**2/2
    Tf = F + (1-F)*b; Vf = F*(1-F)*(1-b)**2; f0 = -2.7
    p_("   F=%.4f b=%.2f: T=%.6f (formula %.6f)  2V=%.6f (formula %.6f)  power ratio %.6f  f_NL %+.2f" % (F, b, T, Tf, V2, 2*Vf, Tf**2, f0/Tf + 10*Vf/(3*Tf**2)))

# 3. causal (white-noise) timing ripples: P(k) ~ delta^2 (k/k*)^3 on scales above the horizon of the rekindling
#    k* = a H at the rekindling (not the gravitational-wave peak frequency of Paper 47): a H = 2.34e5 /Mpc at 20 MeV, g = 10.75,
#    scaling as T g^(1/6) (entropy conservation after the last rekindling; g_s = g assumed)
p_("3. timing ripples of relative size delta, uncorrelated above the horizon at the rekindling: contribution at k = 0.05/Mpc")
def kstar(T, g): return 2.34e5*(T/0.02)*(g/10.75)**(1/6)
for Ts, g in ((0.02, 10.75), (1.0, 75.0), (1e3, 106.75), (1e10, 106.75)):
    ks = kstar(Ts, g)
    for d in (1e-2, 0.14, 0.19):
        p_("   T* = %-7g GeV: k* = aH = %.2e /Mpc, (k/k*)^3 = %.1e, delta = %.2f -> P ~ %.1e   (P_zeta = 2.1e-9)" % (Ts, ks, (0.05/ks)**3, d, d*d*(0.05/ks)**3))

# 3b. nonlinear check: zeta_final = z + [L(z)-L(0)]/4 with L = ln prod X_i; T = 1 + L'/4, f = f0/T + 5 L''/(24 T^2)
p_("3b. nonlinear dependence of the multiplication factor on zeta_0 (finite differences)")
def Lex(z, X0=100.0): return np.log(1 + (X0-1)*np.exp(-4*z*z))          # fixed Q, rho_c(z) = rho_c0 exp(4 z^2), F = 0.01
h = 1e-3; L1 = (Lex(h)-Lex(-h))/(2*h); L2 = (Lex(h)-2*Lex(0)+Lex(-h))/h**2; Tn = 1 + L1/4
p_("   example X0 = 100: L' = %.4f, L'' = %.4f, T = %.4f, f_NL: -2.7 -> %+.2f" % (L1, L2, Tn, -2.7/Tn + 5*L2/(24*Tn*Tn)))
p_("   Planck 2 sigma around f0 = -2.7 allows L'' between %.1f and %.1f at T = 1" % ((-11.1+2.7)*24/5, (9.3+2.7)*24/5))

# 4. effect of the extra expansion on the tests of Paper 52 (pipeline of sinama52.py, theta = 28.9 and 28.7, beta = 0.03, L = 10)
NS = 0.9682; Pz = 2.1e-9; T0 = 2.348e-13; H0 = 1.437e-42; MP = 2.435e18; gst = 106.75; gs0 = 3.91; M11 = 4e16; Aw = 3.0
def Ntop(T, X): return np.log(T0*T*np.sqrt(np.pi**2*gst/90)/(MP*H0)) + np.log((gs0/gst)**(1/3)) - 0.25*np.log(X)
def T_of_H(H): return (90*(H*MP)**2*MP**2/(np.pi**2*gst))**0.25
D = {27.0: {0.03: (0.05564, 3.39, 0.315, -0.098)}, 28.9: {0.03: (0.06153, 3.36, 0.334, -0.110)}}
def conv(thd): a, b = D[27.0][0.03], D[28.9][0.03]; w = (thd-27.0)/1.9; return tuple(x+(y-x)*w for x, y in zip(a, b))
p_("4. Paper 52 tests with the first-fire radiation multiplied by X in later rekindlings (a_rh H_rh/(a_0 H_0) falls by X^(1/4): N_top -> N_top - (1/4) ln X)")
for thd in (28.9, 28.7):
    th = np.radians(thd); eps = brentq(lambda e: 4 - abs(2*(1-2*np.sqrt(e)*np.cos(th))/(e-1) - 1) - NS, 3+1e-9, 4.5)
    n = np.sqrt(eps)*np.cos(th); m = np.sqrt(3)*n*np.tan(th); q = (eps-2*n)/(eps-1); gL = (2/3)*(n-m)/(eps-1); n1, fnl, win, kap = conv(thd)
    for X in (1, 70, 1e3, 1e6, 1e12):
        def parts(lnT):
            Nt = Ntop(np.exp(lnT), X); dN = (Nt - np.log(10.0))/(1+gL); Nd = Nt - dN
            Hd = np.sqrt(Pz)*2*np.pi/(n1*Aw*np.sqrt(2)*(eps-1)*np.exp(-q*dN)); return dN, Nd, Hd, Hd*np.exp(1.5*Nd)
        lnT = brentq(lambda x: x - np.log(T_of_H(parts(x)[3])), np.log(1e3), np.log(1e40)); dN, Nd, Hd, Huv = parts(lnT)
        need = Hd*MP*10*np.exp(gL*dN); gw = (2/np.pi**2)*Huv**2
        ok = (Hd*np.exp(-eps*dN/(eps-1)) < 1.8e-4) and need < M11 and Huv <= 0.1 and gw < 0.05 and np.exp(abs(kap)*Nd) <= 2
        p_("   theta=%.1f X=%-7g dN_k=%.1f N_d=%.2f  S4 need=%.2e GeV  H_UV=%.3f  Om_GW=%.1e  -> %s" % (thd, X, dN, Nd, need, Huv, gw, "PASS" if ok else "fail"))
    p_("   theta=%.1f: self-consistent shift of dN_k is -ln X/(4(1 + gL/4 - q/2)) = -ln X/%.4f (for X = 1e12: %.3f against -ln X/4 = %.3f)" % (thd, 4*(1+gL/4-q/2), -np.log(1e12)/(4*(1+gL/4-q/2)), -np.log(1e12)/4))
open(__file__.replace(".py", "_cikti.txt"), "w", encoding="utf-8").write("\n".join(out)+"\n")
