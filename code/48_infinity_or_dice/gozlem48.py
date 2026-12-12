# -*- coding: utf-8 -*-
"""
gozlem48.py — Makale 48, sürüm 2: kırmızı eğim adaylarının kaymasının ve eğriliğin güncel ölçümlerle karşılaştırılması.
Ölçümler (68% CL; Gauss yaklaşımı):
  dn_s/dlnk: ACT 0,034 ± 0,022; P-ACT 0,0060 ± 0,0055; P-ACT-LB 0,0062 ± 0,0052 (Calabrese ve ark. 2025, JCAP 11, 063, Denk. 2);
             Planck+lensing+BAO −0,0041 ± 0,0067 (Planck 2018 VI).
  n_s (ΛCDM): CMB-SPA 0,9679 ± 0,0033 (Camphuis ve ark. 2025, arXiv:2506.20707); CMB-SPA + DESI DR2 0,9737 ± 0,0025 (McDonough & Ferreira 2025, arXiv:2512.05108).
  10³Ω_K: DESI DR2 + CMB 2,3 ± 1,1 (DESI DR2 II, Tablo V); + Lyα FS 2,1 ± 1,1 (DESI DR2 IV); P-ACT-LB 1,9 ± 1,5.
Model değerleri: kritik duvar α_s kritik48b.py'den (n_s = 0,9682'de); kinasyon belleği α_s = +0,0095 Makale 48'in Planck en iyi uyumunda (n_s = 0,9706),
  ve α_s = (1 − n_s)/3 bağıntısıyla n_s = 0,9737'de.
"""
import numpy as np
out = []
def p(*a):
    s = " ".join(str(x) for x in a); print(s); out.append(s)
D = {"ACT": (0.034, 0.022), "P-ACT": (0.0060, 0.0055), "P-ACT-LB": (0.0062, 0.0052), "Planck18": (-0.0041, 0.0067)}
M = [("Kuvvet yasası duvarı (q ayarlı)", 0.0), ("Kritik duvar k_w = 3", -0.0114), ("Kritik duvar k_w = 6", -0.0063),
     ("Kritik duvar k_w = 10", -0.0039), ("Kritik duvar k_w = 20", -0.0019),
     ("Kinasyon belleği (Planck en iyi, n_s = 0,9706)", 0.0095), ("Kinasyon belleği, n_s = 0,9737", (1 - 0.9737)/3)]
p("(1) Kayma α_s: (model − ölçüm)/σ")
p("   model                                              α_s        ACT     P-ACT  P-ACT-LB  Planck18")
for nm, a in M:
    p(f"   {nm:48s} {a:+.4f}  " + "  ".join(f"{(a - D[k][0])/D[k][1]:+7.2f}" for k in D))
p(f"   Logaritmik duvar (logduvar48.py): n = 2 ⇒ n_s = 1: CMB-SPA'dan {(1 - 0.9679)/0.0033:.1f}σ, CMB-SPA + DESI'den {(1 - 0.9737)/0.0025:.1f}σ.")
p("   Not: kritik duvar α_s değerleri n_s = 0,9682'de; güncel n_s ≈ 0,974'e yeniden ayarlanmadı.")
p("\n(2) Uzaysal eğrilik (Ω_K > 0 açık)")
for lab, (m, s) in {"DESI DR2 + CMB": (2.3e-3, 1.1e-3), "DESI DR2 + Lyα FS + CMB": (2.1e-3, 1.1e-3), "P-ACT-LB": (1.9e-3, 1.5e-3)}.items():
    p(f"   {lab:24s}: Ω_K = {m:+.4f} ± {s:.4f};  düz {m/s:.1f}σ;  Ω_K = −0,001 {(m + 1e-3)/s:.1f}σ;  Ω_K = −0,002 {(m + 2e-3)/s:.1f}σ")
p("   Yaratılış dalı Ω_K → 0⁻ (|Ω_K| ∝ e^{−2N}): veriyle uyumlu; ölçülebilir kapalılık (Ω_K ≲ −0,001) 2,8–3σ'da dışlanır.")
open("/home/claude/m48/kod/gozlem48_cikti.txt", "w", encoding="utf-8").write("\n".join(out) + "\n")
