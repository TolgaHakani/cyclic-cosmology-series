# -*- coding: utf-8 -*-
"""
olcek52.py — Kenar paketinde 4B (moduli) betimlemenin geçerliliği.
Koşul: Hubble ölçeği aralığın KK ölçeğinin altında kalmalı, H·L < 1 (L = l·ℓ₁₁ ⇒ H·l < M₁₁).
Duvarda: l_duvar = L_kip e^{gΔN_k}/ℓ₁₁ ;  duvardan sonra kinasyonda H ∝ e^{1,5N}, L ∝ e^{−N} ⇒ H·L ∝ e^{0,5N}.
Çarpışmada (L ~ ℓ₁₁): H_UV < M₁₁.
Değerler genlik52'den (θ = 28,9°, L_kip = 10ℓ₁₁, A_w = 3, sin α₀ = 1).
Karşılaştırma: Witten 1996 / Banks–Dine 1996 uyumunda M₁₁ ≈ 2 M_GUT ≈ 4×10¹⁶ GeV, aralık ≈ 10 ve daha çok ℓ₁₁.
"""
import numpy as np
MP = 2.435e18
rows = [("β=0,003", 2.51e-3, 0.0222, 62.9, 3.7), ("β=0,010", 7.39e-4, 0.0222, 62.3, 3.7), ("β=0,030", 2.07e-4, 0.0222, 61.6, 3.7)]
out = []
def p_(*a):
    s = " ".join(str(x) for x in a); print(s); out.append(s)
p_("   durum      H_duvar[GeV]   l_duvar   gereken M₁₁ (duvarda)   H_UV·l_UV (=gereken M₁₁, çarpışmada)   M₁₁ = 4e16 GeV ile")
for lab, Hd, g, dN, Nd in rows:
    lw = 10*np.exp(g*dN); Hg = Hd*MP
    need_w = Hg*lw; need_uv = Hg*lw*np.exp(0.5*Nd)
    ok = "geçer" if need_uv < 4e16 else ("yalnız duvarda geçer" if need_w < 4e16 else "duvarda da kalır")
    p_(f"   {lab}    {Hg:9.2e}      {lw:5.1f}       {need_w:9.2e} GeV            {need_uv:9.2e} GeV                    {ok}")
p_("\n   H·L'nin 1'i geçtiği nokta (M₁₁ = 4e16 GeV): duvardan sonra N* = 2 ln(M₁₁/(H_duvar l_duvar)) k e-katı (negatifse duvardan önce).")
for lab, Hd, g, dN, Nd in rows:
    lw = 10*np.exp(g*dN); Ns = 2*np.log(4e16/(Hd*MP*lw)); p_(f"   {lab}: N* = {Ns:+.2f} (N_d = {Nd})")
open("olcek52_cikti.txt", "w", encoding="utf-8").write("\n".join(out) + "\n")
