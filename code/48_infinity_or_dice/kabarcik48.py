# -*- coding: utf-8 -*-
"""
kabarcik48.py — Makale 48 hazırlığı: "yoktan baloncuk" (bubble of something) koşulları, H45'in 4B etkin kuramında.

Friedrich–Hebecker–Walcher 2023 (arXiv:2310.06021) biçimi: O(4) simetrik Öklid topu, merkez düzgün, dış sınırda
dünyanın-sonu (ETW) branı; birleşme: K = 3f'/f = (3/2) T4 (M_Pl = 1), yani T4 = 2 f'/f > 0 gerekir.
   f'' = −(f/3)(φ'² + V),  φ'' + 3(f'/f)φ' = V_φ,  f'² = 1 + (f²/3)(φ'²/2 − V),  V = −e^{−cφ}, c = 2√2 (tek döngü)
Eylem: S = −2π² [ f_b² f'_b + ∫_0^{r_b} f³ V dr ]   (|V(φ_0)| = 1 birimleri; fiziksel S = S/|V_0|).
Lorentz sürekliliği: merkezin ışık konisi içinde AÇIK evren, a(0) = 0, ȧ = 1, φ̇ = 0.
"""
import numpy as np
from scipy.integrate import solve_ivp
out = []
def p_(*a):
    s = " ".join(str(x) for x in a); print(s); out.append(s)
c = 2*np.sqrt(2.0)

p_("(1) Öklid topu: V ≤ 0 iken f'² ≥ 1 → sınırsız (kapalı) gerçek anlıkhal yok; top ancak pozitif gerilimli bir branla kapanır")
def rhsE(r, y):
    f, fp, ph, php, I = y
    V = -np.exp(-c*ph)
    return [fp, -(f/3)*(php*php + V), php, -3*fp/f*php - c*V, f**3*V]
r0 = 1e-4; V0 = -1.0
y0 = [r0 - V0*r0**3/18, 1 - V0*r0**2/6, -c*V0*r0**2/8, -c*V0*r0/4, V0*r0**4/4]
sol = solve_ivp(rhsE, [r0, 6.0], y0, rtol=1e-11, atol=1e-13, dense_output=True, method="DOP853")
p_("   r_b      f_b      f'_b    φ_b      φ'_b     gereken T4 = 2f'/f    T4·f_b/2   S/(2π²)·(−1)   S (|V_0| = 1)")
for rb in [0.1, 0.3, 1.0, 2.0, 3.0, 4.0, 5.0]:
    f, fp, ph, php, I = sol.sol(rb)
    S = -2*np.pi**2*(f*f*fp + I)
    p_(f"   {rb:4.1f}  {f:8.4f} {fp:8.4f} {ph:8.4f} {php:8.4f}     {2*fp/f:10.4f}        {fp:8.4f}    {f*f*fp + I:10.4f}    {S:12.3f}")
p_("   => küçük top (r_b ≪ |V_0|^(−1/2)): düz uzay sınırı, T4 ≈ 2/f_b, S ≈ −2π² f_b² = −8π²/T4² (FHW denk. 56).")
p_("      Her yarıçapta f' ≥ 1: gereken gerilim hep POZİTİF ve T4 ≥ 2/f_b; süpersimetrik (BPS) branda top düzdür, yaratılış yok.")

p_("\n(2) Yaratılan açık evren (k = −1), V = −e^{−cφ}: genişleme → dönüş → ekpirotik büzülme")
def rhsL(t, y):
    a, ad, ph, phd, lnk = y
    V = -np.exp(-c*ph)
    return [ad, -(a/3)*(phd*phd - V), phd, -3*ad/a*phd + c*V, 0.0]
t0 = 1e-4
y0 = [t0 + V0*t0**3/18, 1 + V0*t0**2/6, c*V0*t0**2/8, c*V0*t0/4, 0.0]
def turn(t, y): return y[1]
turn.direction = -1
def small(t, y): return y[0] - 1e-5
small.terminal = True; small.direction = -1
sol = solve_ivp(rhsL, [t0, 50], y0, events=[turn, small], rtol=1e-11, atol=1e-14, dense_output=True, method="DOP853")
tt = sol.t_events[0][0]; yt = sol.y_events[0][0]; tend = sol.t[-1]
p_(f"   dönüş: t = {tt:.4f}, a_max = {yt[0]:.4f}, φ = {yt[2]:.4f}; çöküş: t_c ≈ {tend:.5f}  (|V_0|^(−1/2) birimleri)")
K4 = 0.8346
p_("   büzülme evresi:  −(t−t_c)     N(aH e-kat, dönüşten)   Ω_k = 1/(aH)²    φ̇/H      δ = c − φ̇/H     n_s − 1 ≈ −Kδ")
aH_ref = None
for d in [3e-1, 1e-1, 1e-2, 1e-3, 1e-4, 1e-5, 1e-6]:
    t = tend - d
    if t <= tt: continue
    a, ad, ph, phd, _ = sol.sol(t)
    H = ad/a; X = phd/H; aH = abs(ad)
    if aH_ref is None: aH_ref = aH
    p_(f"      {d:8.0e}      {np.log(aH):+8.3f}            {1/aH**2:10.3e}    {X:8.5f}   {c - X:+.5f}      {-K4*(c - X):+.5f}")
p_("   => açık evren de çekiciye φ̇/H > c yanından yaklaşır (mavi yan); eğrilik payı a⁶ ile söner.")
open("./kabarcik48_cikti.txt", "w", encoding="utf-8").write("\n".join(out) + "\n")
