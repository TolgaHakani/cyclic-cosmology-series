# -*- coding: utf-8 -*-
"""
izoegrilik52.py — Kenar paketinde kalan aksiyon izoeğriliği.
Duvarda dönüşüm (donusum51): ζ = N'(α₀) δα = −n₁ sin α₀ δα  ⇒  P_δα = P_ζ /(n₁² sin²α₀).
Aksiyon sonradan kütle kazanır ve karanlık maddenin R_a payını oluşturursa (yanlış hizalanma, V ∝ 1 − cos α):
   S_a = δρ_a/ρ_a = sin α₀ δα /(1 − cos α₀),   P_S = R_a² P_Sa;  ζ ile tam ilişkili (cos Δ = ±1).
Planck 2018 X: tam ilişkili CDM izoeğriliği için %95 sınır 100 β_iso < 0,1 (k_mid), ilişkisiz ("aksiyon I") 100 β_iso < 3,9.
β_iso = P_S/(P_ζ + P_S) ⇒ R_a,max.
Aksiyon kütlesiz kalırsa homojen enerjisi yoktur, kinetik payı a⁻⁶ ile söner: izoeğrilik oluşmaz.
"""
import numpy as np
out = []
def p_(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); out.append(s)
Pz = 2.1e-9
N1 = {"θ=28,9°, β=0,003": 0.00498, "θ=28,9°, β=0,010": 0.01706, "θ=28,9°, β=0,030": 0.06153}
p_("Kalan aksiyon tayfı ve aksiyon karanlık madde payına sınır (α₀ = π/2 ve α₀ = π/2 ± 0,3):")
p_("   durum                 α₀       P_δα        P_Sa/P_ζ (R_a=1)   R_a,max (tam ilişkili, β<0,001)   R_a,max (ilişkisiz, β<0,039)")
for lab, n1 in N1.items():
    for a0 in [np.pi/2, np.pi/2 - 0.3, np.pi/2 + 0.3]:
        Pda = Pz/(n1**2*np.sin(a0)**2); fac = (np.sin(a0)/(1 - np.cos(a0)))**2
        r = fac*Pda/Pz
        Rc = np.sqrt(0.001/0.999/r); Ru = np.sqrt(0.039/0.961/r)
        p_(f"   {lab:20s}  {a0:5.3f}   {Pda:9.2e}      {r:9.2e}              {Rc:9.2e}                        {Ru:9.2e}")
p_("\nSonuç: aksiyon ya kütlesiz kalmalı (enerjice önemsiz) ya da karanlık maddenin en çok ~10⁻³'ünü oluşturmalı.")
p_("Aksiyon baskın olup bozunursa (eğrilik alanı/kurvaton benzeri) ζ'nin kendisi değişir; bu dal ayrıca hesaplanmalıdır.")
open("izoegrilik52_cikti.txt", "w", encoding="utf-8").write("\n".join(out) + "\n")
