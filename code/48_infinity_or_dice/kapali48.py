# -*- coding: utf-8 -*-
"""
kapali48.py — Makale 48 hazırlığı: "yerel olarak düz, bütününde kapalı" evren (balon yüzeyi) önerisinin sınanması.

(1) Kapalı (S³) yaratılış dalında eğrilik: Battarra–Lehners anlıkhalinin klasikleşen tarihinde Ω_K = −1/ȧ² (k = +1).
    Bugünkü ufuk ölçeğinin büzülme evresinde ufuktan çıktığı anda |Ω_K| ne ise bugün de odur (sıçrama eğriliği korursa).
(2) Gözlem sınırı |Ω_K| için gereken e-kat sayısı ve eğrilik yarıçapı R_K = (c/H_0)/√|Ω_K|.
(3) Sınırsızlık ağırlığıyla beklenen |Ω_K|; işaret öngörüleri (kapalı < 0, açık > 0, düz/simit = 0).
"""
import numpy as np
src = open("./yarat48_ekp.py", encoding="utf-8").read()
exec(src[:src.index("# ------------------------------------------------------------------ (1)")])
out = []
c = 2*np.sqrt(2.0); eps = 4.0; p = 0.25
phiI = -np.pi*eps/((eps - 1)*c)
a0, tc, t, Yv, pp, co = a0_of(c, phiI, 1.223409*np.exp(-1j*np.pi/6))
adot = np.abs(Yv[1])                       # ȧ = i a'  →  |ȧ| = |a'|
OmK = -1/adot**2
p_("(1) Kapalı yaratılış dalı (ε = 4): klasikleşen tarihte eğrilik payı  (N = ln(a|H|), birim S³; a|H| = 1 eğrilik ölçeği)")
p_("     −t         a          N = ln|ȧ|      Ω_K = −1/ȧ²      Im a/Re a")
for tt in [1e-1, 1e-2, 1e-3, 1e-4, 1e-5, 1e-6, 1e-7, 1e-8]:
    i = np.argmin(np.abs(-t - tt))
    p_(f"   {-t[i]:.1e}   {Yv[0][i].real:.4f}     {np.log(adot[i]):+7.3f}       {OmK[i]:+.3e}       {Yv[0][i].imag/Yv[0][i].real:+.1e}")
m = (-t < 1e-4) & (-t > 1e-8)
sl = np.polyfit(np.log(adot[m]), np.log(-OmK[m]), 1)
p_(f"   |Ω_K| ∝ e^({sl[0]:.3f} N)  (beklenen e^(−2N))")
p_("\n(2) Gözlem sınırları için gereken süre (N_h: bugünkü ufuk ölçeğinin çıkışındaki ln(a|H|)); R_K = (c/H_0)/√|Ω_K|, c/H_0 = 4,4 Gpc")
for lab, ok in [("|Ω_K| < 0,0105 (Planck tek başına, 1σ ölçeği)", 0.0105), ("|Ω_K| < 0,002", 0.002), ("|Ω_K| < 0,001", 0.001), ("|Ω_K| < 1e-4 (gelecek)", 1e-4), ("|Ω_K| < 1e-5 (kozmik varyans tabanı ölçeği)", 1e-5)]:
    Nh = 0.5*np.log(1/ok); Rk = 4.4/np.sqrt(ok)
    p_(f"   {lab:48s} N_h ≥ {Nh:5.2f};  R_K ≥ {Rk:7.0f} Gpc = {1/np.sqrt(ok):6.1f} Hubble yarıçapı;  S³ çevresi 2πR_K ≥ {2*np.pi*Rk:8.0f} Gpc")
p_("   Karşılaştırma: gözlenebilir evrenin çapı ≈ 28 Gpc (son saçılma yüzeyi yarıçapı ≈ 14 Gpc).")
p_("\n(3) Yaratılış dalının öngörüsü: |Ω_K| ~ e^{−2 N_h}; sınırsızlık ağırlığı N_h → ∞ ister (olcu48) → Ω_K → 0⁻.")
for Nh in [3.1, 5, 10, 30, 60]:
    p_(f"   N_h = {Nh:5.1f}: Ω_K ≈ −{np.exp(-2*Nh):.1e};  balonun yarıçapı ≈ {np.exp(Nh):.3g} Hubble yarıçapı")
p_("   İşaret tablosu:  kapalı S³ (yaratılış, sınırsızlık): Ω_K < 0, büyüklüğü ölçülemez;  açık (yoktan baloncuk): Ω_K > 0;")
p_("                    tam düz (R³ ya da simit T³; 'hep vardı'): Ω_K = 0.")
open("./kapali48_cikti.txt", "w", encoding="utf-8").write("\n".join(out) + "\n")
