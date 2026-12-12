# -*- coding: utf-8 -*-
"""
genlik52.py — Makale 52 hazırlığı: kenar paketinde genlik ve izotropi koşulları birlikte.
Aksiyon ϑ, kinetik −½Z(∂ϑ)², duvardan uzakta Z = 1/(2x₋²), x₋ ≈ s (bizim branın ayar kinetik işlevi, Makale 48 / donusum48).
Ölçekleme evresinde (ε, eğim ~0) süper-ufuk aksiyon tayfı (ν = 3/2 kipi):  P_δϑ = (ε−1)² H² /(4π² Z) = 2(ε−1)² H² x₋²/(4π²).
  Denetim: ε = 4 ⇒ 18 a²A/(4π²) (Makale 48: P_α = 18a²A/(4π²), V = −A s⁻², H² = |V|/(ε−3)).
Faz α = aϑ: P_α = a² P_δϑ.  Duvarda dönüşüm: P_ζ = n₁² sin²α₀ P_α  (donusum51).
Eğik çekici (V = −s^{−n}t^{−m}): d ln(H s)/dN_k = (ε − 2n)/(ε − 1)  [denetim: P_ζ eğimi = 2(ε−2n)/(ε−1) = n_s − 1].
a x₋ H kip çıkışında = A_w H_d · e^{−(ε−2n)/(ε−1)·ΔN_k}  (A_w = a s_duvar, H_d: duvardaki H).
⇒ H_d = √P_ζ · 2π / [ n₁ A_w √(2(ε−1)²) · e^{−(ε−2n)ΔN_k/(ε−1)} ].
İzotropi: H_kip = H_d e^{−ε ΔN_k/(ε−1)} (H ∝ (aH)^{ε/(ε−1)}).  Duvardan çarpışmaya kinasyon: H_UV = H_d e^{1,5 N_d}.
Öz-tutarlı bütçe: N_top(T_rh) = ΔN_k(1+g) + ln(L_kip/ℓ₁₁), N_d = N_top − ΔN_k, anında ısınma: 3H_UV² M_P² = (π² g*/30) T_rh⁴.
"""
import numpy as np
from scipy.optimize import brentq
out = []
def p_(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); out.append(s)
NS = 0.9682; Pz = 2.1e-9
def ns_of(eps, th):
    p = (1 - 2*np.sqrt(eps)*np.cos(th))/(eps - 1); return 4 - abs(2*p - 1)
T0 = 2.348e-13; H0 = 1.437e-42; MP = 2.435e18; gst = 106.75; gs0 = 3.91
def Ntop(T): return np.log(T0*T*np.sqrt(np.pi**2*gst/90)/(MP*H0)) + np.log((gs0/gst)**(1/3))
def T_of_H(H): return (90*(H*MP)**2*MP**2/(np.pi**2*gst))**0.25         # H M_P birimiyle → GeV
p_("(0) Denetim: eğik çekicide d ln P_ζ/dN_k = 2(ε−2n)/(ε−1) ile n_s − 1:")
fam = {}
for thd in [0.0, 24.0, 27.0, 28.9]:
    th = np.radians(thd); eps = brentq(lambda e: ns_of(e, th) - NS, 3 + 1e-9, 4.5)
    n = np.sqrt(eps)*np.cos(th); m = np.sqrt(3)*n*np.tan(th); fam[thd] = (eps, n, m)
    p_(f"   θ = {thd:4.1f}°: ε = {eps:.4f}, n = {n:.4f}: 2(ε−2n)/(ε−1) = {2*(eps - 2*n)/(eps - 1):+.4f}  (n_s − 1 = {NS - 1:+.4f})")
# donusum51 (A_w = 3) n₁ değerleri
N1 = {(28.9, 0.003): 0.00498, (28.9, 0.010): 0.01706, (28.9, 0.030): 0.06153, (27.0, 0.003): 0.00453, (27.0, 0.010): 0.01549, (27.0, 0.030): 0.05564, (0.0, 0.003): 0.00138, (0.0, 0.010): 0.00459}
Aw = 3.0; gL = {0.0: 0.4533, 24.0: 0.1112, 27.0: 0.0584, 28.9: 0.0222}
p_("\n(1) Genlik → duvardaki H (A_w = 3, sin α₀ = 1); izotropi (kip çıkışındaki H); öz-tutarlı çarpışma ölçeği")
p_("    θ     β      n₁      L_kip/ℓ₁₁   ΔN_k   N_d    H_duvar/M_P   H_kip/M_P    H_UV/M_P    T_rh [GeV]    Ω_GW payı   izotropi")
rows = []
for (thd, beta), n1 in N1.items():
    eps, n, m = fam[thd]; q = (eps - 2*n)/(eps - 1)
    for Lr in [10.0, 100.0]:
        def resid(lnT):
            T = np.exp(lnT); Nt = Ntop(T); dN = (Nt - np.log(Lr))/(1 + gL[thd]); Nd = Nt - dN
            Hd = np.sqrt(Pz)*2*np.pi/(n1*Aw*np.sqrt(2)*(eps - 1)*np.exp(-q*dN))
            Huv = Hd*np.exp(1.5*Nd)
            return lnT - np.log(T_of_H(Huv))
        try:
            lnT = brentq(resid, np.log(1e3), np.log(1e40))
        except ValueError:
            p_(f"   {thd:4.1f}  {beta:5.3f}  {n1:.4f}    {Lr:5.0f}     öz-tutarlı çözüm yok (H_UV ≫ M_P)"); continue
        T = np.exp(lnT); Nt = Ntop(T); dN = (Nt - np.log(Lr))/(1 + gL[thd]); Nd = Nt - dN
        Hd = np.sqrt(Pz)*2*np.pi/(n1*Aw*np.sqrt(2)*(eps - 1)*np.exp(-q*dN)); Huv = Hd*np.exp(1.5*Nd)
        Hk = Hd*np.exp(-eps*dN/(eps - 1)); gw = (2/np.pi**2)*Huv**2
        iso = "geçer" if Hk < 1.8e-4 else "KALIR"
        rows.append((thd, beta, Lr, Hd, Huv, T))
        p_(f"   {thd:4.1f}  {beta:5.3f}  {n1:.4f}    {Lr:5.0f}     {dN:5.1f}  {Nd:4.1f}    {Hd:9.2e}    {Hk:9.2e}   {Huv:9.2e}   {T:9.2e}    {gw:8.1e}    {iso}")
p_("\n    Not: H_UV ≳ 1 M_P çarpışmanın Planck ölçeğinde olduğunu gösterir (etkin kuram dışı); Ω_GW payı BBN sınırı ~0,05 ile karşılaştırılır.")
p_("    Not: ε ve n tam çekici değerleri; duvar yakınındaki tanh düzeltmeleri ve dönüşüm sırasında H'nin değişimi ihmal edildi (mertebe hesabı).")
open("genlik52_cikti.txt", "w", encoding="utf-8").write("\n".join(out) + "\n")
