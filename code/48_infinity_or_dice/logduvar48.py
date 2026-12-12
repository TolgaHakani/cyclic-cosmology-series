# -*- coding: utf-8 -*-
"""
logduvar48.py — Makale 48, sürüm 2: iki döngü logaritmik duvarı yarıçapı tutar mı, kırmızı eğim verir mi?
V = −s^{-2} R^{-4} − B s^{-3} d (ln d)², d = R/R_c − 1 (R_c = 1, B = 1; B > 0 itici kuvvet: −∂_d V_w = (L² + 2L) s^{-3} > 0, L = ln d).
Vadi: (L² + 2L)(1+d)^5 = 4s.  ln|V| = −2 ln s − 4 ln(1+d) + ln(1+r),  r = d L² (1+d)^4 / s;  n_eff = −d ln|V|/d ln s (analitik türev).
"""
import numpy as np
from scipy.optimize import brentq
out = []
def p(*a):
    s = " ".join(str(x) for x in a); print(s); out.append(s)
def L_of(lns):
    f = lambda L: np.log(L*L + 2*L) + 5*np.log1p(np.exp(L)) - np.log(4.0) - lns
    return brentq(f, -1e12, -2 - 1e-12)
def valley(lns):
    L = L_of(lns); d = np.exp(L); r = d*L*L*(1 + d)**4*np.exp(-lns)
    Lp = 1/((2*L + 2)/(L*L + 2*L) + 5*d/(1 + d)); lrp = Lp + 2*Lp/L + 4*d*Lp/(1 + d) - 1
    return L, d, r, 2 + 4*d*Lp/(1 + d) - r/(1 + r)*lrp
n_piv = brentq(lambda x: 1 + 2*np.sqrt(2)*x*(np.sqrt(2)*x - 2*np.sqrt(2))/(2*x*x - 2) - 0.9682, 1.5, 2.0)
p(f"Gözlenen n_s = 0,9682 için gereken n = {n_piv:.5f} (< 2). Vadide n_eff:")
p("   ln s        L = ln d            d            r = V_w/V_Cas      n_eff − 2")
mn = 1e9
for lns in [-1.0, 0.0, 1.0, 2.0, 3.0, 5.0, 8.0, 12.0, 20.0, 40.0]:
    L, d, r, ne = valley(lns); mn = min(mn, ne - 2)
    p(f"  {lns:6.1f}   {L:16.4f}   {d:11.3e}     {r:11.3e}       {ne - 2:+.3e}")
p(f"  En küçük n_eff − 2 = {mn:+.3e} ≥ 0: n ≥ 2 her yerde; kırmızı eğim yok.")
p("  Neden: duvar enerjisi Casimir ile aynı işarette (negatif) ve d ≈ e^{−2√s} ile üstel küçülür; kuvvet ıraksar ama V'ye katkısı sıfıra gider.")
p("  Kırmızı eğim pozitif ve Casimir'e oranı sonlu bir duvar enerjisi ister (Makale 48: r = 4d/(k_w(1+d)) > 0). B < 0 ise kuvvet çekicidir: duvar yok.")
open("/home/claude/m48/kod/logduvar48_cikti.txt", "w", encoding="utf-8").write("\n".join(out) + "\n")
