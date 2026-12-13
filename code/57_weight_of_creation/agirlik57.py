# -*- coding: utf-8 -*-
"""agirlik57.py — (1) w'nin geç zaman kayması sayısal mı?  İndirgenmiş akış s1 = 12, 13,5 ve 15'ten başlatılır; w(s) karşılaştırılır.
(2) Planck birimlerinde ağırlık: gerçek veride Re S_E = w |V̂|/|V| = w κ(N) e^{3N}/H², κ = Ĥ² e^{−3N_k} (başvuru eyeri, |V_SP| = 1);
    SKA kiplerinin çıkışında N = N_ön, H = H_k."""
import numpy as np, sympy as sp, os, runpy
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
here = os.path.dirname(os.path.abspath(__file__)) if "__file__" in globals() else "."
A = runpy.run_path(os.path.join(here, "eylem57.py"), run_name="lib"); E = runpy.run_path(os.path.join(here, "eyer55.py"), run_name="lib"); P4 = 4*np.pi**2; out = []
def p_(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); out.append(s)
eps = 3.00108; c, tc, Vsp, sol = A["saddle"](eps, 0.9824 - 0.9810j); F, Wf = E["flow"](sp.Float(c, 30)); Xs = sp.symbols("X"); Wx = sp.lambdify(Xs, sp.diff(Wf(Xs), Xs), "numpy")
def rhs(s, y):
    X, lnA, ph, Nk, S = y; W = Wf(X)
    return [F(X), W, X*W, -(X*X/2 - 1)*W, P4*1j*(-np.exp(3*lnA - c*ph - s) - 3*np.exp(lnA - s))]
def run(s1):
    a, ap, ph, php, S = sol(s1); return solve_ivp(rhs, [s1, 1600.0], [php/(ap/a), np.log(a), ph, 2*s1/3 + 0j, S], rtol=1e-12, atol=1e-16, method="DOP853", dense_output=True).sol
def onC(r, s):
    X, lnA, ph, Nk, S = r(s); W = Wf(X); Ws = Wx(X)*F(X); WX = W*X; WXs = Ws*X + W*F(X); pot = -np.exp(3*lnA - c*ph - s)
    la = lambda y_: lnA - 1j*y_*W - 0.5*y_*y_*(W + Ws); fi = lambda y_: ph - 1j*y_*WX - 0.5*y_*y_*(WX + WXs)
    y0 = brentq(lambda y_: (la(y_) - 0.5*c*fi(y_)).imag, -0.9, 0.9, xtol=1e-14)
    Sc = S + y0*P4*pot - 0.5j*y0*y0*P4*pot*W*(3 - c*X); th = c*fi(y0).imag
    return (np.exp(-1j*th)*Sc).real, Nk.real, abs(W)**2*np.exp(2*s - 3*Nk.real), (X.imag/X.real)
R = {s1: run(s1) for s1 in (12.0, 13.5, 15.0)}
p_(f"(1) ε = {eps}: w(s), indirgenmiş akışın başlangıcına göre")
for s in (30, 60, 100, 150, 300, 600, 1000, 1500):
    p_(f"   s = {s:5d}: " + ";  ".join(f"s1 = {s1}: w = {onC(R[s1], float(s))[0]:+.4f}" for s1 in R))
p_("(2) Planck birimlerinde ağırlık (w = −157,7; H_k = 1e-4 ve 1,8e-4)")
r = R[15.0]
for Npre in (30, 68, 100, 170, 300, 1000):
    se = brentq(lambda s: r(s)[3].real - Npre, 15.0, 1590.0); w, Nk, kap, imx = onC(r, se)
    l = lambda Hk: (np.log(157.7*kap) + 3*Npre - 2*np.log(Hk))/np.log(10)
    p_(f"   N_ön = {Npre:5d}: κ = {kap:.4f};  log10|Re S_E| = {l(1e-4):.1f} (H_k = 1e-4), {l(1.8e-4):.1f} (1,8e-4);  Im X/Re X = {imx:+.1e}, karesi {imx**2:.1e}")
open(os.path.join(here, "agirlik57_cikti.txt"), "w", encoding="utf-8").write("\n".join(out) + "\n")
