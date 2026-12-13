# -*- coding: utf-8 -*-
"""yon55.py — Hareket yönünün kuantum yayılması.  Potansiyelin eğimine dik modül χ düzdür: kutupta düzgünlük χ' = 0 verir (klasik yön tam).
Kuantum: v = a δχ, v'' + (k² - a''/a) v = 0, a ∝ (-τ)^p, p = 1/(ε-1), ν = 1/2 - p;  δθ = (dδχ/dN_a)/sqrt(2ε);  P_θ(k) duvar anında."""
import numpy as np, os
from scipy.special import hankel1
from scipy.integrate import trapezoid
here = os.path.dirname(os.path.abspath(__file__)) if "__file__" in globals() else "."; out = []
def p_(*a):
    s = " ".join(str(x) for x in a); print(s); out.append(s)
p_("gereken: δθ < 0,10–0,14° (n_s hatası 0,003–0,004)")
for eps, Hw in ((3.00181, 1.2e-4), (3.00181, 4.0e-4), (3.00108, 2.0e-4), (3.00078, 2.0e-4)):
    p = 1/(eps - 1); nu = 0.5 - p; tw = p/Hw; kw = p/tw
    def Pth(k):
        x = k*tw; d = (np.sqrt(np.pi)/2)*np.sqrt(tw)*(x/p)*abs(hankel1(nu - 1, x)); return k**3*d*d/(2*np.pi**2)/(2*eps)
    kc = kw*np.exp(-61.6); lk = np.linspace(np.log(kc) - 60, np.log(kc), 4000); patch = np.sqrt(trapezoid([Pth(np.exp(z)) for z in lk], lk))
    lk2 = np.linspace(np.log(kc), np.log(kw), 6000); allm = np.sqrt(trapezoid([Pth(np.exp(z)) for z in lk2], lk2))
    p_(f" ε = {eps}, H_duvar = {Hw:.1e}: ν = {nu:.5f};  sqrt(P_θ): duvar ölçeğinde {np.degrees(np.sqrt(Pth(kw))):.2e}°, CMB ölçeğinde {np.degrees(np.sqrt(Pth(kc))):.1e}°;  yamanın ortalama sapması (k < k_CMB) {np.degrees(patch):.1e}°;  yama içi rms (k_CMB…k_duvar) {np.degrees(allm):.2e}°;  eğim {np.log(Pth(kc*1.1)/Pth(kc))/np.log(1.1):.3f}")
open(os.path.join(here, "yon55_cikti.txt"), "w", encoding="utf-8").write("\n".join(out) + "\n")
