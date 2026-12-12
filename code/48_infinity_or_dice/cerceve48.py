# -*- coding: utf-8 -*-
"""H45 "Ateşten önce": yarı sonsuz ekpirotik büzülmenin geçmiş tamlığı üç çerçevede.

Zayıf bağlaşımda heterotik M-kuramı: K = -ln s - 3 ln t,  s = Re S ∝ V (Calabi–Yau hacmi), t = Re T ∝ ρ V^{1/3} (ρ: orbifold uzunluğu).
Kanonik alanlar: φ_S = ln s/√2,  φ_T = √(3/2) ln t.  Yörünge: φ_S = φ cosθ, φ_T = φ sinθ.
Ölçekleme çözümü (Einstein çerçevesi): a_E ∝ (−t_E)^p, p = 2/c², φ = (2/c) ln(−t_E)  →  geçmişte (t_E → −∞) φ → +∞, s → ∞ (zayıf bağlaşım).
Çerçeveler (g_F = Ω_F² g_E):
  11B (M-kuramı):      Ω_11 = (Vρ)^{-1/2},  Vρ ∝ s^{2/3} t
  10B heterotik sicim: Ω_str = ρ^{1/2} Ω_11
Geçmiş yönde, L = ln(−t_E) → ∞ iken Ω_F ∝ e^{ω_F L}. Tamlık koşulları (integraller t_E → −∞'da ıraksamalı):
  ışık ışını (4B):            ∫ a_E Ω_F² dt_E   →  p + 2ω_F ≥ −1
  duran gözlemci:             ∫ Ω_F dt_E        →  ω_F ≥ −1
  orbifold momentumlu (11B):  ∫ ρ Ω_11 dt_E     →  σ + ω_11 ≥ −1,  ρ ∝ e^{σ L}
  ölçek çarpanı eğimi:        ln a_F ∝ (p + ω_F) L  (>0: geçmişte sonsuz büyük, geçmişe ortalama genişleme ≤ 0)
Potansiyel ailesi V = −s^{−n} t^{−m}: c(θ) = √2 n cosθ + √(2/3) m sinθ; ölçekleme yörüngesi gradyan yönünde.
Çıktı: cerceve48_cikti.txt
"""
import numpy as np
out = []; p_ = out.append
r2, r23 = np.sqrt(2), np.sqrt(2/3)

def exps(theta_deg, c):
    th = np.radians(theta_deg)
    p = 2/c**2
    k_s = r2*np.cos(th)*(2/c)                 # ln s = k_s L
    k_t = r23*np.sin(th)*(2/c)                # ln t = k_t L
    k_V = k_s; k_rho = k_t - k_s/3           # ln V, ln ρ
    w11 = -0.5*(k_V + k_rho)
    wst = w11 + 0.5*k_rho
    k_xi = k_t - k_s                          # ξ ∝ t/s
    return dict(p=p, w11=w11, wst=wst, sig=k_rho, kV=k_V, kxi=k_xi)

def report(theta, c, lab):
    e = exps(theta, c); p = e["p"]
    rows = []
    for nm, w in (("Einstein", 0.0), ("11B", e["w11"]), ("10B sicim", e["wst"])):
        null_ok = p + 2*w >= -1; obs_ok = w >= -1
        rows.append(f"{nm}: ω={w:+.3f}, ln a eğimi={p+w:+.3f}, ışık {'tam' if null_ok else 'EKSİK'} ({p+2*w:+.3f}), gözlemci {'tam' if obs_ok else 'EKSİK'}")
    y_ok = e["sig"] + e["w11"] >= -1
    p_(f"  {lab}: θ={theta:+5.1f}°, c={c:.3f}, p={p:.3f}; ln V={e['kV']:+.3f}L, ln ρ={e['sig']:+.3f}L, ln ξ={e['kxi']:+.3f}L")
    for r in rows: p_("     " + r)
    p_(f"     orbifold momentumlu (11B): {'tam' if y_ok else 'EKSİK'} ({e['sig']+e['w11']:+.3f})")
    return all([p + 2*w >= -1 and w >= -1 for w in (0, e["w11"], e["wst"])]) and y_ok and e["kxi"] < 0

p_("(1) Makale 47'nin pencere değerleri (dal 1: c ≈ b_eff(1−%1,2); dal 2)")
ok_all = True
for th in (0, 10, 20, 28, -10, -20, -28):
    be = 2*r2*np.cos(np.radians(abs(th)))
    for c, lab in ((be*(1-0.0118), "dal 1"), (None, None)):
        if c is None: continue
        ok_all &= report(th, c, lab)
for th, c2 in ((0, 2.568), (20, 2.510), (28, 2.457)):
    ok_all &= report(th, c2, "dal 2")
p_(f"  => pencerenin tamamında üç çerçevede tamlık ve geçmişte ξ → 0: {ok_all}")

# (2) Hangi c'de 11B çerçevesinde tamlık bozulur? (θ = 0 tarama)
p_("\n(2) θ = 0'da çerçeve koşullarının c'ye göre sınırları")
for c in (1.0, 1.5, 2.0, 2.45, 2.8, 4, 8, 20, 100):
    e = exps(0, c); p = e["p"]
    p_(f"  c={c:6.2f}: p={p:.3f}, ln a_11 eğimi={p+e['w11']:+.3f}, ışık(11B)={p+2*e['w11']:+.3f}, ışık(sicim)={p+2*e['wst']:+.3f}, orbifold={e['sig']+e['w11']:+.3f}")
p_("  (her sütunda ≥ −1 tamlık demektir; ln a eğimi > 0 geçmişte sonsuz büyük ölçek demektir)")

# (3) Potansiyel: V = −s^{−n} t^{−m}; gradyan yönünde ölçekleme: tanθ = √(2/3) m / (√2 n) = m/(√3 n)
p_("\n(3) Potansiyel ailesi V = −s^(−n) t^(−m) ve dilaton aksiyonunun b'si")
for n, m in ((2, 0), (1.976, 0), (2, 0.5), (2, -0.5), (1, 0), (3, 0)):
    th = np.degrees(np.arctan2(r23*m, r2*n)); c = np.hypot(r2*n, r23*m)
    be = 2*r2*np.cos(np.radians(th))
    p_(f"  n={n}, m={m}: θ={th:+.1f}°, c={c:.4f}, b_eff={be:.4f}, b/c−1={be/c-1:+.4f}")
p_("  => m = 0 (T'den bağımsız potansiyel) ise θ = 0 ve b/c = 2/n: ölçekten bağımsızlık tam olarak V ∝ −(Re S)^−2 demektir.")
p_("     m ≠ 0 yörüngeyi döndürür ve b/c < 1 yapar (mavi tayf): gözlenen kırmızı eğim m ≈ 0 ister.")
p_("  Kapalı biçim (m = 0): ε = n², n_s − 1 = −2 n (2 − n)/(n² − 1)")
from scipy.optimize import brentq
for ns in (0.9650, 0.9682, 0.9714):
    n = brentq(lambda x: -2*x*(2-x)/(x*x-1) - (ns-1), 1.8, 2.0)
    p_(f"     n_s = {ns}: n = {n:.4f}, ε = {n*n:.3f}")

open("cerceve48_cikti.txt", "w").write("\n".join(out) + "\n")
print("\n".join(out))
