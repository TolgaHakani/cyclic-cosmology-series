# -*- coding: utf-8 -*-
"""
ortak51.py — Makale 51: tek parametreli (N_b) ortak olabilirlik, iki dal için.
  Planck 2018: Makale 48 v2'nin profil Δχ²(b) (mavi48_profil.json; b sabit, öteki 6 parametre + A_planck yeniden uyduruldu).
  Kalıntı biçimi iki dalda aynı: P ∝ (k/k*)^{n_s−1} exp{−3b[(k/k*)^{−1/3} − 1]}.
     kapalı dal: b = 0,02072 e^{−(N−10,38)/3};  açık dal (Varsayım K): b = 0,02459 e^{−(N−10,38)/3}  (acikdal51.py)
  Eğrilik: |Ω_K| = e^{−2(N_b − 5,85)};  kapalı Ω_K < 0, açık Ω_K > 0.
  DESI DR2 IV (Lyα) + CMB: 10³Ω_K = 2,1 ± 1,1.  (Bu değer CMB'yi de içerir: Planck ile kısmen çift sayım — yaklaşık.)
  Karşılaştırma: düz ΛCDM (b = 0, Ω_K = 0).
"""
import json, numpy as np
from scipy.interpolate import CubicSpline
out = []
def p_(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); out.append(s)
prof = json.load(open("mavi48_profil.json"))
bs = np.array(sorted(float(k) for k in prof)); dc = np.array([prof[k][0] for k in sorted(prof, key=float)])
cs = CubicSpline(bs, dc)
def dchi_P(b):
    return np.where(b <= bs[-1], cs(np.minimum(b, bs[-1])), np.nan)
mu, sg = 2.1e-3, 1.1e-3
C0 = 5.851
amp = {"kapalı": (0.02072, -1), "açık (Varsayım K)": (0.02459, +1)}
chi_LCDM = (mu/sg)**2
p_(f"Düz ΛCDM: Planck Δχ² = 0, DESI χ² = {(mu/sg)**2:.2f}  → toplam {chi_LCDM:.2f}")
N = np.linspace(8.2, 25, 6801)
for lab, (A, sgn) in amp.items():
    b = A*np.exp(-(N - 10.38)/3); OK = sgn*np.exp(-2*(N - C0))
    chP = dchi_P(b); chD = ((OK - mu)/sg)**2; tot = chP + chD
    ok = np.isfinite(tot); i = np.nanargmin(np.where(ok, tot, np.inf))
    p_(f"\n{lab}:")
    p_(f"   en iyi N_b = {N[i]:.2f}: b = {b[i]:.4f}, Ω_K = {OK[i]:+.2e};  Planck Δχ² = {chP[i]:+.2f}, DESI χ² = {chD[i]:.2f}, "
       f"toplam = {tot[i]:.2f}  (ΛCDM'e göre Δχ² = {tot[i] - chi_LCDM:+.2f})")
    for Nv in [8.5, 9.0, 9.5, 10.0, 11.0, 12.0, 15.0, 20.0]:
        j = np.argmin(abs(N - Nv))
        p_(f"   N_b = {Nv:5.1f}: b = {b[j]:.4f}, Ω_K = {OK[j]:+.2e}, Planck Δχ² = {chP[j]:+.2f}, DESI χ² = {chD[j]:.2f}, toplam = {tot[j]:.2f}")
    # %95 aralık (tek parametre, Δχ² = 3,84 iki yanlı; 2,71 tek yanlı)
    sel = ok & (tot - tot[i] < 3.84)
    p_(f"   Δχ² < 3,84 aralığı: N_b ∈ [{N[sel].min():.2f}, {N[sel].max():.2f}{'+' if N[sel].max() >= N[-1] - 0.01 else ''}]  "
       f"(Ω_K ∈ [{sgn*np.exp(-2*(N[sel].max() - C0)):+.1e}, {sgn*np.exp(-2*(N[sel].min() - C0)):+.1e}])")
p_("\nNot: Planck profili düz evren varsayımıyla hesaplandı; Ω_K ~ 10⁻³ CMB'yi ancak açısal çap uzaklığı ve merceklenme yoluyla")
p_("etkiler, ki bunlar DESI+CMB değerinde zaten var. Bu yüzden bu ortak olabilirlik yaklaşık bir karşılaştırmadır.")
open("ortak51_cikti.txt", "w", encoding="utf-8").write("\n".join(out) + "\n")
