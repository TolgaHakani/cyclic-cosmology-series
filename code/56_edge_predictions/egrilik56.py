# -*- coding: utf-8 -*-
"""egrilik56.py — Yaratılış eyerinin bıraktığı eğrilik.  Tam eyerde eğrilik payı |Ω_K| = |1/a'^2| (Öklid Friedmann denkleminde 1 terimi) ve N_k;
|Ω_K| e^{2 N_k} sabittir, dolayısıyla bugün |Ω_K,0| ≈ A e^{-2 N_ön}; eğim düzeltmesi Δn_s ≈ 1/N_ön (Makale 55) ile birlikte."""
import runpy, numpy as np, os
here = os.path.dirname(os.path.abspath(__file__)) if "__file__" in globals() else "."
E = runpy.run_path(os.path.join(here, "eyer55.py"), run_name="lib"); out = []
def p_(*a):
    s = " ".join(str(x) for x in a); print(s); out.append(s)
for eps, n in ((3.00181, 1.5168), (3.00108, 1.51645)):
    c, tc, XW, sol = E["history"](eps, smax=3000); ns = lambda X: 1 + 2*(X*X/2 - 2*n*X/c)/(X*X/2 - 1)
    for s in (9.0, 12.0, 15.0):
        Ok = abs(XW(s)[2]); Nk = sol(s)[1].real; p_(f"ε = {eps}: s = {s:.0f}: N_k = {Nk:.2f}, |Ω_K| = {Ok:.2e}, |Ω_K| e^(2 N_k) = {Ok*np.exp(2*Nk):.3f}")
    A = abs(XW(15.0)[2])*np.exp(2*sol(15.0)[1].real); p_(f"  |Ω_K,0| ≈ {A:.2f} e^(-2 N_ön)")
    from scipy.optimize import brentq
    for Npre in (3.3, 5, 10, 30, 68, 100, 170, 300, 1000):
        if Npre < 10.5: p_(f"   N_ön = {Npre}: log10|Ω_K,0| = {np.log10(A) - 2*Npre/np.log(10):.1f}  (eğim: indirgenmiş akış s ≥ 15'ten geçerli)"); continue
        se = brentq(lambda s: sol(s)[1].real - Npre, 15.0, 2900.0); X = sol(se)[0]; al = ((ns(sol(se + 1)[0]) - ns(sol(se - 1)[0]))/(sol(se + 1)[1] - sol(se - 1)[1])).real
        p_(f"   N_ön = {Npre}: log10|Ω_K,0| = {np.log10(A) - 2*Npre/np.log(10):.1f};  Δn_s = {ns(X).real - ns(c):+.4f};  koşu α_s = {al:+.1e}")
    p_(f"   |Ω_K,0| = 1e-3 için N_ön = {0.5*np.log(A/1e-3):.1f};  1e-4 için {0.5*np.log(A/1e-4):.1f}")
open(os.path.join(here, "egrilik56_cikti.txt"), "w", encoding="utf-8").write("\n".join(out) + "\n")
