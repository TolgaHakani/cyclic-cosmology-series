# -*- coding: utf-8 -*-
"""Makale 47 / Paper 47 — H45 icin tayf sinamasi: kinetik bagli entropik mekanizma hangi alan uzayinda calisir?

Mekanizma (Fertig-Lehners-Mallwitz 2014; Ijjas-Lehners-Steinhardt 2014):
  L = R/2 - (1/2)(dphi)^2 - (1/2) e^{-b phi} (dchi)^2 + V0 e^{-c phi},   (V = -V0 e^{-c phi})
  Ekpirotik olcekleme cozumu: a ~ (-t)^p, p = 2/c^2, eps = c^2/2, eps > 3 <=> c > sqrt6.
  chi pertürbasyonu: u = z dchi, z = a sqrt(f) ~ (-tau)^n,  n = (p - b/c)/(1 - p)
  u'' + (k^2 - n(n-1)/tau^2) u = 0  ->  nu = |n - 1/2|,  n_s - 1 = 3 - 2 nu.
  Olcekten bagimsiz iki dal: n = -1 (b = c; FLM) ve n = 2 (b = 6/c - 2c; Sengupta 2026'nin isaret
  uzlasimiyla b* = 2c - 6/c). Her iki dalda |b| >= sqrt6 gerekir (c >= sqrt6).
Alan uzayi geometrisi: dphi^2 + e^{-b phi} dchi^2 metriginin Gauss egriligi K = -b^2/4, yani |b| = 2 sqrt(-K).
  (1) H45'in uc bran modulleri (RS, esit egrilik): sympy ile K.
  (2) Heterotik M-kurami: Kahler potansiyeli -ln(S+Sbar) - 3 ln(T+Tbar): K_S = -2, K_T = -2/3.
  (3) Dilaton yonunden theta acisiyla ilerleyen ekpirotik yorunge: b_eff = 2 sqrt2 cos(theta).
  (4) S = V (Calabi-Yau hacmi), T = rho V^{1/3} (orbifold boyu rho) ile izinli d ln rho / d ln V araligi.
Cikti: tayf47_cikti.txt
"""
import numpy as np
import sympy as sp
from scipy.optimize import brentq

out = []
p_ = out.append
NS, SNS = 0.9682, 0.0032          # Balkenhol vd. 2025 (arXiv:2512.10613)

# (1) bran modulleri
u, h = sp.symbols('u h', positive=True)
F = 2 - u**2 - h**2
x = [u, h]; dF = [sp.diff(F, v) for v in x]
g = sp.Matrix(2, 2, lambda i, j: (6/F if i == j else 0) + sp.Rational(3, 2)*dF[i]*dF[j]/F**2)
gi = g.inv()
Gm = [[[sp.simplify(sum(gi[a, d]*(sp.diff(g[d, b], x[c]) + sp.diff(g[d, c], x[b]) - sp.diff(g[b, c], x[d]))/2 for d in range(2)))
        for c in range(2)] for b in range(2)] for a in range(2)]
def Rm(a, b, c, d):
    return sp.diff(Gm[a][b][d], x[c]) - sp.diff(Gm[a][b][c], x[d]) + sum(Gm[a][c][e]*Gm[e][b][d] - Gm[a][d][e]*Gm[e][b][c] for e in range(2))
Ric = sp.Matrix(2, 2, lambda b, d: sum(Rm(a, b, a, d) for a in range(2)))
Rs = sp.simplify(sum(gi[i, j]*Ric[i, j] for i in range(2) for j in range(2)))
K_bran = float(Rs/2)
p_(f"(1) H45 bran modulleri: Ricci skaleri {Rs}, Gauss K = {K_bran:.4f}, |b| = 2 sqrt(-K) = {2*np.sqrt(-K_bran):.4f}")

# (2) Kahler modulleri: metrik (n/2)(dx^2+dy^2)/x^2
X, Y, n = sp.symbols('X Y n', positive=True)
gk = sp.diag(n/2/X**2, n/2/X**2)
# 2B konformal duz metrik e^{2s}(dx^2+dy^2): K = -e^{-2s} Laplace(s)
s_ = sp.log(sp.sqrt(n/2)/X)
Kk = sp.simplify(-sp.exp(-2*s_)*(sp.diff(s_, X, 2) + sp.diff(s_, Y, 2)))
p_(f"(2) Kahler -n ln(T+Tbar): K = {Kk};  dilaton n=1: {float(Kk.subs(n,1)):.3f}, hacim n=3: {float(Kk.subs(n,3)):.4f}")
for nn, lab in ((1, "dilaton S"), (3, "orbifold T"), (12, "H45 bran modulleri (esdeger)")):
    p_(f"    {lab}: |b| = 2 sqrt(2/n) = {2*np.sqrt(2/nn):.4f}  (gereken >= sqrt6 = {np.sqrt(6):.4f})")

# (3) tayf indisi
def ns(b, c):
    pp = 2/c**2; nn = (pp - b/c)/(1 - pp); return 4 - abs(2*nn - 1)
p_("\n(3) n_s(b, c): bran modulleri (|b| = 0.8165), her iki isaret, c >= sqrt6")
for c in (np.sqrt(6), 3, 5, 10):
    p_(f"    c={c:.2f}: b=+0.8165 -> n_s={ns(0.8165, c):.2f};  b=-0.8165 -> n_s={ns(-0.8165, c):.2f}")
# gereken en kucuk |b| (her c >= sqrt6 icin, n_s = 0.9682 veren)
bmin = []
for c in np.linspace(np.sqrt(6), 12, 400):
    for sgn, br in ((1, (0.5*c, 2*c)), (-1, (0.01, 3*c))):
        f = lambda bb: ns(sgn*bb, c) - NS
        try:
            bmin.append(brentq(f, *br))
        except ValueError:
            pass
p_(f"    n_s = {NS} icin c >= sqrt6 bolgesinde gereken en kucuk |b| = {min(bmin):.3f}")

# (4) dilaton yonu
bS = 2*np.sqrt(2)
p_("\n(4) Dilaton aksiyonu entropik alan: b_eff = 2 sqrt2 cos(theta); n_s = 0.9682 icin c ve eps")
th_rows = []
for th_deg in (0, 10, 20, 25, 28, 30, 32):
    be = bS*np.cos(np.radians(th_deg))
    sol = []
    for br in ((np.sqrt(6)*0.999, 0.999*be), (0.999*be, 3*be)):  # dal 1 (b>c hafif kirmizi)
        try:
            c = brentq(lambda cc: ns(be, cc) - NS, *br); sol.append(c)
        except ValueError:
            pass
    # dal 2: b = -(2c - 6/c) yakini (isaret ters bagimlilik)
    try:
        c2 = brentq(lambda cc: ns(-be, cc) - NS, np.sqrt(6)*1.0001, 20)
    except ValueError:
        c2 = np.nan
    ok = [c for c in sol if c > np.sqrt(6)]
    p_(f"    theta={th_deg:2d} deg: b_eff={be:.3f};  dal 1 c={', '.join(f'{c:.3f} (eps={c*c/2:.2f})' for c in ok) or 'yok (c<sqrt6)'};  dal 2 c={c2:.3f}" + (f" (eps={c2*c2/2:.2f})" if np.isfinite(c2) else ""))
    th_rows.append((th_deg, ok, c2))
# kesin aci siniri (dal 1): b_eff >= c_min ~ sqrt6 * (1+Delta), Delta kucuk
thmax1 = np.degrees(np.arccos(np.sqrt(6)/bS))
p_(f"    dal 1 aci siniri ~ arccos(sqrt6 / 2sqrt2) = {thmax1:.1f} derece")
# dal 2 aci siniri: 2c - 6/c = b_eff >= sqrt6 icin c >= sqrt6
thmax2 = thmax1
p_(f"    dal 2 icin de b_eff >= sqrt6 gerekir: aci siniri ayni, {thmax2:.1f} derece")
# 1-sigma bandi dal 1 icin theta=0
for target in (NS - SNS, NS + SNS):
    c = brentq(lambda cc: ns(bS, cc) - target, np.sqrt(6)*1.0001, bS*0.99999)
    p_(f"    theta=0, n_s={target:.4f}: c={c:.4f}, b/c-1 = {bS/c-1:.4f}")

# (5) S = V, T = rho V^{1/3}; kanonik: dphi_S = d ln s / sqrt2, dphi_T = sqrt(3/2) d ln t
p_("\n(5) Yorunge yonu: d ln rho = lam d ln V ise tan(theta) = sqrt(3) |lam + 1/3|")
for lam in (-1, -2/3, -1/2, -1/3, -1/6, 0, 0.5, 1):
    th = np.degrees(np.arctan(np.sqrt(3)*abs(lam + 1/3)))
    p_(f"    lam = {lam:+.3f}: theta = {th:5.1f} deg  {'izinli' if th <= thmax1 else 'disli'}")
lam_lo = -1/3 - np.tan(np.radians(thmax1))/np.sqrt(3); lam_hi = -1/3 + np.tan(np.radians(thmax1))/np.sqrt(3)
p_(f"    izinli aralik: d ln rho / d ln V in [{lam_lo:.3f}, {lam_hi:.3f}]  (sabit V'de saf bran yaklasmasi, lam = +-inf: disli)")

open("tayf47_cikti.txt", "w").write("\n".join(out) + "\n")
print("\n".join(out))
