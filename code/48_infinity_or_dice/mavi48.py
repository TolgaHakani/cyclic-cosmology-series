# -*- coding: utf-8 -*-
"""mavi48.py — Madde 5 (Makale 48 geliştirme): yaratılış dalının büyük ölçeklerdeki mavi kalıntısı ve düşük ℓ verisinden N'ye sınır.
Kalıntı (Makale 48, olcu48.py): pivotta eğime katkı b(N) = K|d0| e^{−(N−N0)/3}, K = 0,8346, d0 = −0,02482, N0 = 10,38
(N: yaratılıştan pivot kipinin çıkışına e-kat, ln k biriminde). Kip k, N(k) = N + ln(k/k*)'da çıkar ⇒
    P(k) = A (k/k*)^{n_s−1} exp{−3b[(k/k*)^{−1/3} − 1]},   b ≥ 0   (yaklaşık çekiciye doğrusal durulma; b(k) küçükken geçerli).
Olabilirlik: Planck 2018 plik-lite TTTEEE + düşük ℓ TT (Commander) + düşük ℓ EE (SimAll); düzenek planck48.py'dendir.
b sabitken öteki 6 parametre (ω_b, ω_c, 100θ, τ, ln A, n_s) + A_planck yeniden uydurulur: profil Δχ²(b).
"""
import os, time, json, numpy as np
exec(open("/home/claude/m48/kod/planck48_cekirdek.py", encoding="utf-8").read())
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq
K4, d0, N0 = 0.8346, 0.02482, 10.38
b_of_N = lambda N: K4*d0*np.exp(-(N - N0)/3)
N_of_b = lambda b: N0 + 3*np.log(K4*d0/b)
thP = np.array([0.022383, 0.12011, 1.040909, 0.0543, 3.0448, 0.96605])
F6 = list(range(6))
p_("(1) Güç yasası (b = 0) en iyi uyumu")
J_pl = jac("PL", thP, F6)
R0 = solve("PL", thP, J_pl, F6, label="PL"); show("PL", R0)
J7 = np.zeros((7, J_pl.shape[1])); J7[:6] = R0["J"]
res = {0.0: R0}
p_("\n(2) Profil: b sabit, öteki parametreler yeniden uydurulur")
p_("     b        N (b'den)    n_s      τ        Δχ² toplam   yüksek ℓ   düşük ℓ TT   düşük ℓ EE   P(k=2e-4)/P_PL")
p_(f"   0.0000      ∞         {R0['th'][5]:.4f}   {R0['th'][3]:.4f}     +0.00")
for b in [0.002, 0.005, 0.01, 0.015, 0.02, 0.03, 0.045]:
    th = np.append(res[max(res)]["th"][:6], b)
    Jb = J7.copy(); Jb[:6] = jac("MAVI", th, F6)[:6] if b == 0.002 else J7[:6]
    if b == 0.002: J7[:6] = Jb[:6]
    r = solve("MAVI", th, J7, F6, n_iter=4, label=f"b={b}")
    res[b] = r; d = r["parts"] - R0["parts"]
    sup = np.exp(-3*b*((2e-4/0.05)**(-1/3) - 1))
    p_(f"   {b:.4f}   {N_of_b(b):7.2f}      {r['th'][5]:.4f}   {r['th'][3]:.4f}     {r['tot'] - R0['tot']:+.2f}       {d[0]:+.2f}      {d[1]:+.2f}        {d[2]:+.2f}        {sup:.3f}")
    json.dump({str(k): [float(v["tot"] - R0["tot"])] + [float(x) for x in v["th"]] for k, v in res.items()},
              open("/home/claude/m48/kod/mavi48_profil.json", "w"))
bs = np.array(sorted(res)); dc = np.array([res[x]["tot"] - R0["tot"] for x in bs])
cs = CubicSpline(bs, dc); bb = np.linspace(0, bs[-1], 4001); cc = cs(bb); j = cc.argmin()
p_(f"\n(3) Profilin en küçüğü: b = {bb[j]:.4f} (N = {N_of_b(bb[j]) if bb[j] > 0 else np.inf:.2f}), Δχ² = {cc[j]:+.2f}")
for lev, lab in [(2.71, "%95 (tek yanlı, Δχ² = 2,71)"), (3.84, "Δχ² = 3,84")]:
    k_ = np.where((bb > bb[j]) & (cc - cc[j] > lev))[0]
    if len(k_): bm = bb[k_[0]]; p_(f"    {lab}: b < {bm:.4f}  ⇒  N > {N_of_b(bm):.2f}")
    else: p_(f"    {lab}: tarama aralığında sınır yok (b ≤ {bs[-1]})")
p_(f"    Ölçek: b(N) = {K4*d0:.4f} e^(−(N − {N0})/3); b(8) = {b_of_N(8):.4f}, b(10) = {b_of_N(10):.4f}, b(15) = {b_of_N(15):.4f}")
p_(f"    [CAMB çağrısı: {NCAMB[0]}, süre {time.time() - T0:.0f} s]")
open("/home/claude/m48/kod/mavi48_cikti.txt", "w", encoding="utf-8").write("\n".join(out) + "\n")
