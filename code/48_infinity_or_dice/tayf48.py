# -*- coding: utf-8 -*-
"""Makale 48 — kinasyon → tek döngü ekpirozu geçişinin EVRENSEL tayf tablosu ve çözümsel asimptotik yasa.

Çerçeve (gecis48.py ile aynı): L = R/2 − ½(∂φ)² − ½ e^{−bφ}(∂χ)² + V0 e^{−cφ},  b = c = 2√2.
  X = φ̇/H, n = −ln a;  dX/dn = −(3 − X²/2)(c − X);  d ln|aH|/dn = X²/2 − 1;  d ln z/dn = −1 + bX/2.
Tayf yalnız x = ln(k/k_orta)'nın fonksiyonudur (k_orta: X = (√6 + c)/2 anında ufku terk eden mod):
  ln P(k) = sabit + F(x).  Serbest olan iki sayı: genlik ve k_orta (geçişin zamanı).

T1  F(x) tablosu, x ∈ [−16, 30], adım 0,1 (ψ = 0) ve ψ = 27° (tamlık sınırına yakın) için.
T2  Yakınsama: κ_i = 150 ve 400.
T3  Çözümsel asimptotik yasa (birinci mertebe tedirgeme):
      z''/z = [2 + c δ ε/((ε−2)(ε−1)²)]/τ²,  δ = c − X ∝ (−τ)^p,  p = (ε−3)/(ε−1)
      1 − n_s = K_ε δ_çıkış,  K_ε = −p I(p) c ε (ε−1)^{p−2}/(ε−2),
      I(p) = −cos(πp/2) 2^{1−p} (p−2)(p+1) Γ(p−3)
      ⇒ 1 − n_s ∝ k^{−p}:  α_s = p (1 − n_s),  β_s = −p α_s,  ln P = sabit + (1 − n_s*)/p · (k/k*)^{−p}.
    Tek döngü (ε = 4): p = 1/3, K = 0,8346.
Çıktı: tayf48_tablo.npz, tayf48_cikti.txt
"""
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
from scipy.interpolate import CubicSpline
from scipy.special import gamma

out = []; p_ = out.append
r2, s6 = np.sqrt(2), np.sqrt(6)
c = b = 2*r2

def make_bg(psi_deg=0.0, eps0=1e-7, n_max=46.0):
    ps = np.radians(psi_deg)
    XS0, XT0 = s6*np.cos(ps), s6*np.sin(ps)
    if psi_deg == 0.0: XS0 += eps0
    def rhs(n, y):
        XS, XT, A, L = y; X2 = XS*XS + XT*XT
        return [-(3 - X2/2)*(c - XS), +(3 - X2/2)*XT, X2/2 - 1, -1 + b*XS/2]
    if psi_deg != 0.0:
        sc = 1 + eps0; XS0 *= sc; XT0 *= sc
    return solve_ivp(rhs, [0, n_max], [XS0, XT0, 0.0, 0.0], method='DOP853', rtol=1e-12, atol=1e-14, dense_output=True, max_step=0.01)

def _Q(bgs, n):
    XS, XT = bgs.sol(n)[:2]; X2 = XS*XS + XT*XT
    m = -1 + b*XS/2; r = X2/2 - 1; m_n = (b/2)*(-(3 - X2/2)*(c - XS))
    return m_n + m*r + m*m, m, r

def spectrum(bgs, lnk_grid, kap_i=150.0, kap_f=1e-3):
    """ln[k³|δχ|²]; ikinci mertebe adyabatik (WKB) vakum başlangıcı (gecis48.py ile aynı)."""
    lnP = []
    nmax = bgs.t[-1]; hh = 1e-4
    for lnk in lnk_grid:
        n_i = brentq(lambda n: bgs.sol(n)[2] - (lnk - np.log(kap_i)), 0, nmax)
        n_f = brentq(lambda n: bgs.sol(n)[2] - (lnk - np.log(kap_f)), 0, nmax)
        XS, XT, A, L = bgs.sol(n_i)
        Q, m, r = _Q(bgs, n_i); Qn = (_Q(bgs, n_i + hh)[0] - _Q(bgs, n_i - hh)[0])/(2*hh)
        w2 = kap_i**2 - Q; w = np.sqrt(w2)
        dlnw = -(2*r*Q + Qn)/(2*w2)
        fr, fi = -m - 0.5*dlnw, -w
        def rhs(n, y):
            XS, XT, A, dr, di, pr, pi = y; X2 = XS*XS + XT*XT
            f = 3 - X2/2 - b*XS; k2 = np.exp(2*(lnk - A))
            return [-(3 - X2/2)*(c - XS), (3 - X2/2)*XT, X2/2 - 1, pr, pi, f*pr - k2*dr, f*pi - k2*di]
        s_ = solve_ivp(rhs, [n_i, n_f], [XS, XT, A, 1.0, 0.0, fr, fi], method='DOP853', rtol=1e-11, atol=1e-15)
        amp2 = s_.y[3, -1]**2 + s_.y[4, -1]**2
        lnP.append(3*lnk + np.log(amp2) - 2*L - np.log(2) - lnk + np.log(kap_i/w))
    return np.array(lnP)

def table(psi, x_grid, kap_i=150.0):
    if psi == 0.0:
        bg = make_bg(n_max=52.0)
        Xm = 0.5*(s6 + c)
    else:
        bg = make_bg(psi_deg=psi, eps0=1e-4, n_max=140.0)
        Xm = 0.5*(s6*np.cos(np.radians(psi)) + c)
    n_mid = brentq(lambda n: bg.sol(n)[0] - Xm, 0, bg.t[-1])
    A_mid = bg.sol(n_mid)[2]
    F = spectrum(bg, x_grid + A_mid, kap_i=kap_i)
    return bg, A_mid, F

# ------------------------------------------------------------------ T1
x = np.round(np.arange(-16.0, 30.0001, 0.1), 6)
bg0, A0, F0 = table(0.0, x)
cs0 = CubicSpline(x, F0)
p_("T1  Evrensel tayf fonksiyonu F(x), x = ln(k/k_orta), ψ = 0  (461 mod)")
p_("       x     n_s = 1 + F'    α_s = F''     β_s = F'''")
for xx in (-12, -8, -4, 0, 2, 4, 5, 6, 7, 8, 10, 12, 16, 20, 26):
    p_(f"    {xx:+6.1f}   {1 + cs0(xx, 1):.5f}    {cs0(xx, 2):+.5f}    {cs0(xx, 3):+.5f}")
p_(f"    sınırlar: n_s(−16) = {1 + cs0(-15.5, 1):.4f} (kinasyon 4 − 2√3 = {4 - 2*np.sqrt(3):.4f});  n_s(+29) = {1 + cs0(29.0, 1):.6f}")

xq = np.round(np.arange(-12.0, 26.0001, 0.2), 6)          # ψ = 27°: daha seyrek ızgara
bg27, A27, F27 = table(27.0, xq)
cs27 = CubicSpline(xq, F27)
p_("\n    ψ = 27° (geçmişte T hızı; tamlık sınırı 30°): aynı x tanımıyla")
for xx in (0, 4, 6, 8, 12, 16, 20):
    p_(f"    {xx:+6.1f}   n_s = {1 + cs27(xx, 1):.5f}    α_s = {cs27(xx, 2):+.5f}")

# ------------------------------------------------------------------ T2
xs = np.round(np.arange(-10.0, 22.0001, 2.0), 6)
F_b = spectrum(bg0, xs + A0, kap_i=400.0)
d = F_b - cs0(xs); d -= d.mean()
p_(f"\nT2  Yakınsama (ψ = 0): κ_i = 400 ile κ_i = 150 arasındaki fark, |ΔF|_maks = {np.abs(d).max():.1e} (sabit kayma çıkarıldı)")

# ------------------------------------------------------------------ T3
def I_p(p):  return -np.cos(np.pi*p/2)*2**(1 - p)*(p - 2)*(p + 1)*gamma(p - 3)
def K_eps(eps):
    p = (eps - 3)/(eps - 1); cc = np.sqrt(2*eps)
    return -p*I_p(p)*cc*eps*(eps - 1)**(p - 2)/(eps - 2), p
K4, p4 = K_eps(4.0)
p_("\nT3  Çözümsel asimptotik yasa (birinci mertebe):  1 − n_s = K_ε δ_çıkış,  δ = c − X,  çıkış: k = |aH|")
p_(f"    tek döngü ε = 4: p = {p4:.4f}, I(p) = {I_p(p4):.4f}, K = {K4:.4f}")
p_("       x     δ_çıkış     (1−n_s)/δ_çıkış  [sayısal]     α_s/(1−n_s)    β_s/α_s")
for xx in (6.0, 8.0, 10.0, 12.0, 14.0, 16.0, 18.0):
    n_ex = brentq(lambda n: bg0.sol(n)[2] - (xx + A0), 0, bg0.t[-1])
    dl = c - bg0.sol(n_ex)[0]
    p_(f"    {xx:+6.1f}   {dl:.5f}     {-cs0(xx, 1)/dl:.4f}                      {cs0(xx, 2)/(-cs0(xx, 1)):.4f}         {cs0(xx, 3)/cs0(xx, 2):+.4f}")
p_(f"    => sayısal oran δ → 0 iken çözümsel K = {K4:.4f} değerine, α_s/(1−n_s) → p = 1/3'e, β_s/α_s → −1/3'e yaklaşıyor.")
p_("    Diğer döngü mertebeleri (aynı yasa, b = c varsayımıyla):")
for eps in (4.0, 9.0, 16.0):
    K, p = K_eps(eps)
    p_(f"      ε = {eps:.0f}: p = α_s/(1−n_s) = {p:.4f}, K = {K:.4f}")
p_("    Asimptotik biçim:  ln P(k) = ln A + (1 − n_s*)/p · [(k/k*)^(−p) − 1]   (tek döngü: p = 1/3)")
# asimptotik biçimin tam tayftan sapması, pivot n_s* = 0,9682 için
xp = brentq(lambda t: 1 + cs0(t, 1) - 0.9682, 2.0, 12.0)
p_(f"    n_s* = 0,9682 (x_p = {xp:.3f}) için asimptotik biçim / tam tayf:")
for u, lab in ((-5.3, "ℓ ≈ 2"), (-3.2, "ℓ ≈ 30"), (-1.6, "ℓ ≈ 150"), (1.6, "ℓ ≈ 3500")):
    ex = cs0(xp + u) - cs0(xp)
    asy = (1 - 0.9682)/p4*(np.exp(-p4*u) - 1)
    p_(f"      ln(k/k*) = {u:+.1f} ({lab}): tam P/P* = {np.exp(ex):.4f}, asimptotik = {np.exp(asy):.4f}, oran = {np.exp(asy - ex):.4f}")

np.savez("./tayf48_tablo.npz", x=x, F=F0, x27=xq, F27=F27)
open("./tayf48_cikti.txt", "w", encoding="utf-8").write("\n".join(out) + "\n")
print("\n".join(out))
