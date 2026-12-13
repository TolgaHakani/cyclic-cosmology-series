# -*- coding: utf-8 -*-
"""uzat57.py — Re S_E'nin geç zaman davranışı: tam eyer (s ≤ 16) + tek değişkenli akış (Makale 55) ile s = 3000'e kadar.
İndirgenmiş değişkenler: d ln a/ds = W(X), dφ/ds = X W, dN_k/ds = −(X²/2 − 1) W, dS_E/ds = 4π² i e^{−s}(a³V − 3a), V = −e^{−cφ}.
|V_SP| = 1 birimleri; H = W e^{s}.  Çıktı: Re S_E(N_k) ve κ = H² e^{−3 N_k} (Planck birimlerine çeviri: |V_SP| = H_k² e^{−3 N_ön}/κ)."""
import numpy as np, sympy as sp, os, runpy
from scipy.integrate import solve_ivp
here = os.path.dirname(os.path.abspath(__file__)) if "__file__" in globals() else "."
A = runpy.run_path(os.path.join(here, "eylem57.py"), run_name="lib"); E = runpy.run_path(os.path.join(here, "eyer55.py"), run_name="lib"); P4 = 4*np.pi**2; out = []
def p_(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); out.append(s)
for eps in (3.00108, 3.00181, 3.0):
    c, tc, Vsp, sol = A["saddle"](eps, 0.9824 - 0.9810j); F, Wf = E["flow"](sp.Float(c, 30))
    def rhs(s, y):
        X, lnA, ph, Nk, S = y; W = Wf(X); a = np.exp(lnA)
        return [F(X), W, X*W, -(X*X/2 - 1)*W, P4*1j*(-np.exp(3*lnA - c*ph - s) - 3*a*np.exp(-s))]
    def start(s1):
        a, ap, ph, php, S = sol(s1); return [php/(ap/a), np.log(a), ph, 2*s1/3 + 0j, S]
    r = solve_ivp(rhs, [12.0, 16.0], start(12.0), rtol=1e-12, atol=1e-16, method="DOP853"); S16 = sol(16.0)[4]
    p_(f"== ε = {eps}: denetim s = 12 → 16: indirgenmiş Re S_E = {r.y[4, -1].real:+.5f}, tam eyer {S16.real:+.5f};  Im: {r.y[4, -1].imag:+.3f} / {S16.imag:+.3f}")
    r = solve_ivp(rhs, [15.0, 3000.0], start(15.0), rtol=1e-12, atol=1e-16, method="DOP853", dense_output=True)
    for s in (16, 30, 60, 100, 150, 300, 600, 1000, 1500, 2000, 3000):
        X, lnA, ph, Nk, S = r.sol(s); W = Wf(X); kap = np.exp(2*np.log(abs(W)) + 2*s - 3*Nk.real); pot = -np.exp(3*lnA - c*ph - s)
        p_(f"   s = {s:5d}: N_k = {Nk.real + (sol(15.0)[0]*0).real:7.1f};  Re S_E = {S.real:+.4f};  Im(a³V(−t)) = {pot.imag:+.2e} (Re {pot.real:+.3f});  κ = H² e^(−3N_k) = {kap:.4f};  V/H² = {(3 - X*X/2).real:+.5f}")
open(os.path.join(here, "uzat57_cikti.txt"), "w", encoding="utf-8").write("\n".join(out) + "\n")
