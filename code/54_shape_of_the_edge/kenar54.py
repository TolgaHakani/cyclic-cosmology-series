# -*- coding: utf-8 -*-
"""kenar54.py — Varsayım E'nin biçimi: kenar çekicisi V = -s^{-n} t^{-m}, n_s - 1 = 2(ε-2n)/(ε-1), ε = n² + m²/3.
K = -ln s - 3 ln t eşlemesinde (s = Re f_+ = 1/g_+², L = t s^{-1/3}):
  V = -e^{aK} s^{-b}:  m = 3a, n = a + b;      11B: E_4 ∝ -L^α V_CY^{β_v}:  n = 4/3 + α/3 - β_v, m = 2 - α.
Sınanan biçimler: (i) -e^{K/2} g_+^{2b} (yalnız bağlaşımın koşusu); (ii) -e^{K/2} g_+² L^γ; (iii) -e^{K/2} g_+² [1 + γ0 ln(L/L0)]."""
import numpy as np
from scipy.optimize import brentq
out = []
def p_(*a):
    s = " ".join(str(x) for x in a); print(s); out.append(s)
NS = 0.9682
eps = lambda n, m: n*n + m*m/3
tilt = lambda n, m: 2*(eps(n, m) - 2*n)/(eps(n, m) - 1)
def fam(thd):
    th = np.radians(thd); f = lambda e: tilt(np.sqrt(e)*np.cos(th), np.sqrt(3*e)*np.sin(th)) - (NS - 1)
    e = brentq(f, 3 + 1e-12, 4.5); return np.sqrt(e)*np.cos(th), np.sqrt(3*e)*np.sin(th), e
p_("1) n_s = 0,9682 ailesi.  a = m/3, b = n - a;  α = 2 - m, β_v = 4/3 + α/3 - n, γ = α - 1/2")
p_("   θ        n        m        ε        n+m-3     a        b        α        β_v       γ       -3β_v-(ε-3)")
for thd in [24.0, 27.0, 28.5, 28.7, 28.9, 28.93]:
    n, m, e = fam(thd); a = m/3; b = n - a; al = 2 - m; bv = 4/3 + al/3 - n
    p_(f"  {thd:5.2f}  {n:.4f}  {m:.4f}  {e:.4f}  {n+m-3:+.4f}  {a:.4f}  {b:.4f}  {al:.4f}  {bv:+.5f}  {al-0.5:.4f}  {-3*bv-(e-3):+.2e}")
p_("   Sınır noktası n = m = 3/2: ε = 3, n_s = 1, θ = 30°:  V = -(st)^{-3/2} = -e^{K/2}/s = -e^{K/2} g_+²;  11B: E_4 ∝ -L^{1/2}, V_CY'den bağımsız.")
p_("   Doğrusal mertebede: n_s - 1 = δn + δm = 1/3 - 2α/3 - β_v;  ε - 3 = 3δn + δm = -3β_v  (son sütun: kalan, ikinci mertebe).")
p_("\n2) (i) Yalnız ayna bağlaşımının koşusu, V = -e^{K/2} s^{-b}: m = 3/2, n = 1/2 + b")
for b in [0.96, 0.9687, 0.98, 1.0, 1.02, 1.0334]:
    n, m = 0.5 + b, 1.5; p_(f"   b = {b:.4f}: n_s - 1 = {tilt(n, m):+.4f}, ε = {eps(n, m):.4f}" + ("  (ε < 3: ekpirotik çekici değil)" if eps(n, m) < 3 else ""))
bstar = brentq(lambda b: tilt(0.5 + b, 1.5) - (NS - 1), 0.8, 1.0); p_(f"   n_s = 0,9682 için b = {bstar:.4f}, ε = {eps(0.5+bstar, 1.5):.4f} < 3  ->  kırmızı eğim yalnız bağlaşımın koşusuyla elde edilemez.")
p_("\n3) (ii) V = -e^{K/2} g_+² L^γ:  n = 3/2 + γ/3, m = 3/2 - γ;  ε - 3 = 4γ²/9 ≥ 0 her γ için")
g = brentq(lambda g: tilt(1.5 + g/3, 1.5 - g) - (NS - 1), 1e-6, 0.3); n, m = 1.5 + g/3, 1.5 - g; e = eps(n, m)
thg = np.degrees(np.arctan(m/(np.sqrt(3)*n)))
p_(f"   n_s = 0,9682  ->  γ = {g:.5f}  (doğrusal: (3/2)(1-n_s) = {1.5*(1-NS):.5f});  n = {n:.5f}, m = {m:.5f}, ε = {e:.6f} (4γ²/9 = {4*g*g/9:.6f}), θ = {thg:.3f}°")
p_(f"   yaratılış çarpanı cos[πε/(ε-1)] = {np.cos(np.pi*e/(e-1)):+.5f};  L büyüme üssü g_L = 2(n-m)/(3(ε-1)) = {2*(n-m)/(3*(e-1)):.5f} /k-e-kat")
for nsv in [0.96, 0.965, 0.9682, 0.97, 0.975]:
    gg = brentq(lambda g: tilt(1.5 + g/3, 1.5 - g) - (nsv - 1), 1e-6, 0.3); p_(f"   n_s = {nsv}: γ = {gg:.4f}, θ = {np.degrees(np.arctan((1.5-gg)/(np.sqrt(3)*(1.5+gg/3)))):.3f}°")
p_("\n4) (iii) Logaritmik biçim F = 1 + γ0 ln(L/L0): yerel γ_eff = γ0/(1 + γ0 ln(L/L0)); kip çıkışı boyunca ln L, g_L ΔN_k kadar büyür")
gL = 2*(n - m)/(3*(e - 1)); dN = 61.6
for lnL in [0.0, 1.0, 3.0]:
    g0 = g*(1)/(1 - g*lnL) if g*lnL < 1 else np.nan     # CMB ölçeğinde γ_eff = γ olacak biçimde
    geff = lambda x: g0/(1 + g0*x)
    dns = -(2/3)*(geff(lnL + gL*1.0) - geff(lnL))       # e-kat başına n_s değişimi (doğrusal mertebe n_s - 1 = -2γ/3)
    p_(f"   CMB'de ln(L/L0) = {lnL}: γ0 = {g0:.4f};  α_s = dn_s/dln k ≈ {dns:+.2e};  61,6 e-katta Δn_s = {-(2/3)*(geff(lnL + gL*dN) - geff(lnL)):+.4f}")
open("kenar54_cikti.txt", "w", encoding="utf-8").write("\n".join(out) + "\n")
