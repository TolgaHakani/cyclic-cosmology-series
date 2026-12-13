# -*- coding: utf-8 -*-
"""neff58.py — İlk ateşten kalan kütleçekim dalgalarının ΔN_eff'i.  Üretimde Ω_GW = (2/π²) H_UV² (Makale 52).
ΔN_eff = (8/7)(11/4)^{4/3} ρ_GW/ρ_γ |bugün,   ρ_GW/ρ_γ = Ω_GW (g*/2) (g*s0/g*)^{4/3} / D^{4/3};  g* = 106,75, g*s0 = 3,91; D: sonraki entropi seyreltmesi.
Girdi: tum56_tablo.csv (Makale 56; doğrudan ölçütü geçen (köşe, evre) noktaları)."""
import numpy as np, csv, os
here = os.path.dirname(os.path.abspath(__file__)) if "__file__" in globals() else "."
out = []
def p_(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); out.append(s)
T = [x for x in csv.DictReader(open(os.path.join(here, "tum56_tablo.csv"), encoding="utf-8")) if x["direct"] == "True"]; Huv = np.array([float(x["Huv"]) for x in T]); og = (2/np.pi**2)*Huv**2
def dneff(om, g=106.75, D=1.0): return (8/7)*(11/4)**(4/3)*om*(g/2)*(3.91/g)**(4/3)/D**(4/3)
p_(f"{len(T)} geçen nokta: H_UV = {Huv.min():.4f} … {Huv.max():.4f} (ortanca {np.median(Huv):.4f});  Ω_GW = {og.min():.1e} … {og.max():.1e} (ortanca {np.median(og):.1e})")
p_(f"çarpan ΔN_eff/Ω_GW = {dneff(1.0):.3f} (g* = 106,75);  g* = 228,75 (MSSM) için {dneff(1.0, 228.75):.3f}")
for g, D, lab in ((106.75, 1.0, "g* = 106,75, seyreltme yok"), (228.75, 1.0, "g* = 228,75, seyreltme yok"), (106.75, 3.3e2, "gravitino seyreltmesi D = 3,3e2 (m32 = 1e10 GeV)"), (106.75, 1.1e4, "D = 1,1e4 (m32 = 1e7 GeV)")):
    d = dneff(og, g, D); p_(f"   {lab}: ΔN_eff = {d.min():.1e} … {d.max():.1e} (ortanca {np.median(d):.1e}; %95 {np.percentile(d, 95):.1e})")
p_(f"sınamanın sınırı H_UV = 0,1: Ω_GW = {(2/np.pi**2)*0.01:.1e}, ΔN_eff = {dneff((2/np.pi**2)*0.01):.1e}")
open(os.path.join(here, "neff58_cikti.txt"), "w", encoding="utf-8").write("\n".join(out) + "\n")
