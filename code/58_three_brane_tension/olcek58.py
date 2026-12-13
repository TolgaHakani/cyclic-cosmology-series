# -*- coding: utf-8 -*-
"""olcek58.py — Ön evrede geriye doğru ölçekler.  K = −ln(S+S̄) − 3 ln(T+T̄), V ∝ −s^{−n} t^{−m}; s = CY hacmi (ℓ11⁶), L = t s^{−1/3} = aralık (ℓ11).
Ölçekleme çözümünde (ε = n² + m²/3) k-e-kat başına geriye doğru:  d ln s = 2n/(ε−1),  d ln t = (2m/3)/(ε−1),  d ln H = −ε/(ε−1).
4B Planck biriminde:  M11 = (s^{2/3} t)^{−1/2} [M_P² ∝ M11² v L],  m_CY = M11 s^{−1/6},  m_aralık = M11/L,  M_s = s^{−1/2} (zayıf bağlaşım),  g_s² ∝ L³ = t³/s.
(Mertebe 1 çarpanlar üsleri değiştirmez.)"""
import numpy as np, os
here = os.path.dirname(os.path.abspath(__file__)) if "__file__" in globals() else "."
out = []
def p_(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); out.append(s)
for thd, (n, m) in {28.9: (1.5168, 1.4503), 28.7: (1.5226, 1.4438)}.items():
    eps = n*n + m*m/3; ds = 2*n/(eps - 1); dt = (2*m/3)/(eps - 1); dH = -eps/(eps - 1); dL = dt - ds/3; dM11 = -0.5*(2*ds/3 + dt)
    r = {"ln s (CY hacmi)": ds, "ln t": dt, "ln L (aralık/ℓ11)": dL, "ln g_s² (∝ L³)": 3*dL, "ln H": dH, "ln M11": dM11, "ln(H/M11)": dH - dM11, "ln(H L/M11) [aralık KK]": dH - dM11 + dL,
         "ln(H/m_CY)": dH - dM11 + ds/6, "ln(H/M_s)": dH + ds/2, "ln(m_CY/M_P)": dM11 - ds/6, "ln α_GUT⁻¹ (∝ s)": ds}
    p_(f"== θ = {thd}°: n = {n}, m = {m}, ε = {eps:.5f};  geriye doğru k-e-kat başına:")
    for k, v in r.items(): p_(f"   d {k:28s} = {v:+.4f}")
    for Lex in (10.0, 30.0):
        Lw = Lex*np.exp(-dL*61.6); N1 = np.log(Lex)/(-dL)
        p_(f"   L_çıkış = {Lex:.0f} ℓ11 (duvarda {Lw:.0f}):  L = ℓ11 olduğu yer: çıkıştan {N1:.0f} k-e-kat önce;  N_ön = 100, 300, 1000'de L/ℓ11 = " + ", ".join(f"{Lex*np.exp(dL*N):.2g}" for N in (100, 300, 1000)))
    p_("   N_ön (çıkıştan önce) :  log10 s/s_çıkış ;  log10 (H/M11)/(çıkıştaki) ;  log10 (H/M_s)/(çıkıştaki) ;  log10 g_s²/(çıkıştaki)")
    for N in (30, 100, 300, 1000):
        p_(f"   {N:5d}: {ds*N/np.log(10):+8.1f} ; {(dH - dM11)*N/np.log(10):+8.1f} ; {(dH + ds/2)*N/np.log(10):+8.1f} ; {3*dL*N/np.log(10):+6.2f}")
open(os.path.join(here, "olcek58_cikti.txt"), "w", encoding="utf-8").write("\n".join(out) + "\n")
