# -*- coding: utf-8 -*-
"""
sinama52.py — Kenar paketinin beş sınaması tek hesapta (+ dönüşüm denetimi).
Köşeler: θ ∈ {28,5; 28,7; 28,9}°, β ∈ {0,01; 0,03}, L_kip ∈ {10; 30} ℓ₁₁, A_w = 3, sin α₀ = 1.
Girdiler: n₁, f_NL(π/2), pencere, κ ortancası (donusum51; θ < 28,9° için 27°–28,9° arası doğrusal ara değer).
S1 genlik   : P_ζ = n₁² · 2(ε−1)² (a x₋ H)²/(4π²) ⇒ H_duvar (öz-tutarlı e-kat bütçesiyle)            [genlik52]
S2 izotropi : H_kip = H_duvar e^{−εΔN_k/(ε−1)} < 1,8×10⁻⁴ M_P                                         [dnk51]
S3 izoeğrilik: aksiyonun karanlık madde payı R_a < √(0,001/0,999)·n₁ (tam ilişkili, Planck 2018 X)  [izoegrilik52]
S4 4B geçerlilik: H_duvar·l_duvar < M₁₁ = 4×10¹⁶ GeV (bugünkü Witten/Banks–Dine değeri)             [olcek52]
S5 enerji bütçesi: H_UV = H_duvar e^{1,5N_d} ≤ 0,1 M_P ve Ω_GW ≈ (2/π²)H_UV² < 0,05                   [butce52]
S6 dönüşüm : f_NL(π/2) Planck 2σ içinde (−11,1; 9,3) ve CY kayması e^{|κ|N_d} ≤ 2                     [donusum51]
"""
import numpy as np
from scipy.optimize import brentq
out = []
def p_(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); out.append(s)
NS = 0.9682; Pz = 2.1e-9; T0 = 2.348e-13; H0 = 1.437e-42; MP = 2.435e18; gst = 106.75; gs0 = 3.91; M11 = 4e16; Aw = 3.0
def ns_of(eps, th): p = (1 - 2*np.sqrt(eps)*np.cos(th))/(eps - 1); return 4 - abs(2*p - 1)
def Ntop(T): return np.log(T0*T*np.sqrt(np.pi**2*gst/90)/(MP*H0)) + np.log((gs0/gst)**(1/3))
def T_of_H(H): return (90*(H*MP)**2*MP**2/(np.pi**2*gst))**0.25
# donusum51 (A_w = 3): θ → {β: (n₁, f_NL(π/2), pencere, κ ortanca)}
D = {27.0: {0.01: (0.01549, 5.89, 0.114, 0.011), 0.03: (0.05564, 3.39, 0.315, -0.098)},
     28.9: {0.01: (0.01706, 6.20, 0.124, 0.004), 0.03: (0.06153, 3.36, 0.334, -0.110)}}
def conv(thd, beta):
    a, b = D[27.0][beta], D[28.9][beta]; w = (thd - 27.0)/1.9
    return tuple(x + (y - x)*w for x, y in zip(a, b))
p_("Köşe                              S1 H_duvar   S2 izotropi        S3 R_a sınırı   S4 4B (gereken M₁₁)     S5 H_UV / Ω_GW          S6 f_NL, pencere, kayma     sonuç")
summary = []
for thd in [28.5, 28.7, 28.9]:
    th = np.radians(thd); eps = brentq(lambda e: ns_of(e, th) - NS, 3 + 1e-9, 4.5)
    n = np.sqrt(eps)*np.cos(th); m = np.sqrt(3)*n*np.tan(th); q = (eps - 2*n)/(eps - 1); gL = (2/3)*(n - m)/(eps - 1)
    for beta in [0.01, 0.03]:
        n1, fnl, win, kap = conv(thd, beta)
        for Lr in [10.0, 30.0]:
            def parts(lnT):
                T = np.exp(lnT); Nt = Ntop(T); dN = (Nt - np.log(Lr))/(1 + gL); Nd = Nt - dN
                Hd = np.sqrt(Pz)*2*np.pi/(n1*Aw*np.sqrt(2)*(eps - 1)*np.exp(-q*dN)); return dN, Nd, Hd, Hd*np.exp(1.5*Nd)
            try:
                lnT = brentq(lambda x: x - np.log(T_of_H(parts(x)[3])), np.log(1e3), np.log(1e40))
            except ValueError:
                p_(f"θ={thd} β={beta} L={Lr:.0f}: öz-tutarlı çözüm yok"); continue
            dN, Nd, Hd, Huv = parts(lnT)
            Hk = Hd*np.exp(-eps*dN/(eps - 1)); s2 = Hk < 1.8e-4
            Ra = np.sqrt(0.001/0.999)*n1
            lw = Lr*np.exp(gL*dN); need = Hd*MP*lw; s4 = need < M11
            gw = (2/np.pi**2)*Huv**2; s5 = (Huv <= 0.1) and (gw < 0.05)
            drift = np.exp(abs(kap)*Nd); s6 = (-11.1 < fnl < 9.3) and drift <= 2
            ok = s2 and s4 and s5 and s6
            summary.append((thd, beta, Lr, ok, dN, Nd, np.exp(lnT), lw, eps, n, m, Hk))
            p_(f"θ={thd:4.1f}° β={beta:.2f} L_kip={Lr:3.0f}ℓ₁₁   {Hd:8.1e}    {Hk:7.1e} {'✓' if s2 else '✗'}       <{Ra:7.1e}       {need:7.1e} GeV {'✓' if s4 else '✗'}        {Huv:7.1e} / {gw:7.1e} {'✓' if s5 else '✗'}     {fnl:+5.1f}, %{100*win:3.0f}, ×{drift:4.2f} {'✓' if s6 else '✗'}     {'GEÇER' if ok else 'kalır'}")
p_(f"\nGeçen köşeler: {sum(x[3] for x in summary)} / {len(summary)}: " + "; ".join(f"θ={x[0]}°, β={x[1]}, L_kip={x[2]:.0f}" for x in summary if x[3]))
for x in summary:
    if x[3]: p_(f"   ayrıntı θ={x[0]}°: ε = {x[8]:.4f}, n = {x[9]:.4f}, m = {x[10]:.4f}, ΔN_k = {x[4]:.1f}, N_d = {x[5]:.2f}, T_rh = {x[6]:.2e} GeV, l_duvar = {x[7]:.1f}, H_kip = {x[11]:.1e}")
p_("S3 her köşede bir öngörüdür (aksiyon karanlık maddenin en çok ~10⁻³'ü); S4 bugünkü M₁₁ ile, duvar anındaki CY hacmine bağlıdır.")
open("sinama52_cikti.txt", "w", encoding="utf-8").write("\n".join(out) + "\n")
