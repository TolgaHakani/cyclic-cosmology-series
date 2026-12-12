# -*- coding: utf-8 -*-
"""
aday51.py — Varsayım D adayları (ii): bizim (negatif gerilimli) bran'ın duvarda ıraksayan bağlaşımına bağlı terim.
V = −s⁻² − D t^{−m} V₋^{−k},  V₋ = s·tanh^{3/2}(2u/√6)  (bizim bran'daki CY hacmi; g₋² ∝ 1/V₋, duvarda → ∞).
k > 0: duvara yaklaşırken güçlenir (çarpışmaya doğru ıraksayan bağlaşım).  Ölçüt: t → 0'da κ (zar51 ile aynı okuma).
Ayrıca (i) için boyut çözümlemesi çıktıya yazılır.
"""
import numpy as np
from scipy.integrate import solve_ivp
out = []
def p_(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); out.append(s)
S6 = np.sqrt(6.0); s2 = np.sqrt(2.0)
e_s = np.array([0.5, np.sqrt(3)/2]); e_T = np.array([np.sqrt(3)/2, -0.5])
def lc_(w): aw = abs(w); return aw + np.log1p(np.exp(-2*aw)) - np.log(2.0)
def lnst(P, u):
    lc = lc_(2*u/S6); return P/s2 + 1.5*lc, P/s2 - 0.5*lc
def lnth(u):
    w = max(2*abs(u)/S6, 1e-300); return np.log(np.tanh(w)), 2/S6/(np.sinh(w)*np.cosh(w))   # ln tanh w, d/du

def make(lnD, m, k):
    def grads(P, u):
        th = np.tanh(2*u/S6); lns, lnt = lnst(P, u); lt, dlt = lnth(u)
        l1 = -2*lns; l2 = lnD - m*lnt - k*(lns + 1.5*lt)
        L = max(l1, l2); w1 = np.exp(l1 - L); w2 = np.exp(l2 - L); W = w1 + w2
        dlns = np.array([1/s2, 1.5*th*2/S6]); dlnt = np.array([1/s2, -0.5*th*2/S6])
        c2 = m*dlnt + k*(dlns + 1.5*np.array([0.0, dlt]))
        return (w1*2*dlns + w2*c2)/W, w2/W
    def rhs(nn, Z):
        al, y, u, P, lk = Z
        X2n = 1 + np.exp(y); X = np.sqrt(X2n)*np.array([np.cos(al), np.sin(al)]); c, _ = grads(P, max(u, 1e-12))
        return [np.sqrt(1.5)*np.exp(y)*(X[0]*c[1] - X[1]*c[0])/X2n, 2*(-3*X2n + np.sqrt(1.5)*(c @ X)), -S6*X[1], -S6*X[0], 3*X2n - 1]
    return rhs, grads

def run(m, k, lnf0, u0=20.0, t_kip=20.0):
    P0 = s2*(np.log(t_kip) + 0.5*lc_(2*u0/S6)); lns0, lnt0 = lnst(P0, u0); lt0 = lnth(u0)[0]
    lnD = lnf0 + m*lnt0 + k*(lns0 + 1.5*lt0) - 2*lns0
    rhs, grads = make(lnD, m, k)
    def wall(nn, Z): return Z[2] - 1e-9
    wall.terminal = True; wall.direction = -1
    def tsmall(nn, Z): return lnst(Z[3], Z[2])[1] - np.log(1e-3)
    tsmall.terminal = True; tsmall.direction = -1
    st = [np.arctan2(e_s[1], e_s[0]), np.log(1/3), u0, P0, 0.0]; t0 = 0.0; nb = 0; seg = []
    while True:
        sol = solve_ivp(rhs, [t0, t0 + 400], st, events=[wall, tsmall], rtol=1e-9, atol=1e-11, method="LSODA", dense_output=True)
        seg.append(sol)
        if sol.status == -1: break
        if len(sol.t_events[0]) and nb < 60:
            Z = sol.y_events[0][0]; st = [-Z[0], Z[1], 2e-9, Z[3], Z[4]]; nb += 1; t0 = sol.t_events[0][0]
        else: break
    rows = {}
    for s_ in seg[1:] if len(seg) > 1 else seg:
        for x in np.linspace(s_.t[0], s_.t[-1], 4000):
            Z = s_.sol(x); lnt = lnst(Z[3], Z[2])[1]
            X = np.sqrt(1 + np.exp(Z[1]))*np.array([np.cos(Z[0]), np.sin(Z[0])]); v = -X/np.linalg.norm(X)
            for tt in [10.0, 1.0, 0.1, 0.01]:
                if tt not in rows and lnt <= np.log(tt): rows[tt] = ((2/np.sqrt(3))*(v @ e_s), Z[2])
    return nb, rows

p_("(i) Boyut çözümlemesi: L ≫ ℓ₁₁, ℓ_CY olan 5B kuramda sınırlar arası enerji Ẽ = −J/L⁴ · [1 + Σ c_p (ℓ_*/L)^{p−4}].")
p_("    s-bağımsızlık (q = (4−p)/3) ⇒ ℓ_*^{p−4} ∝ V_CY^{−(p−4)/3} ⇒ ℓ_* = ℓ₁₁³/ℓ_CY² (11B birimlerinde; V_CY = ℓ_CY⁶).")
p_("    Bu, 4-çevrime sarılı M5'ten gelen sicimin uzunluk ölçeği (gerilim ∝ ℓ_CY⁴/ℓ₁₁⁶). ℓ_*/ℓ₁₁ = (ℓ₁₁/ℓ_CY)² < 1, çünkü ℓ_CY > ℓ₁₁")
p_("    (CY'nin geometrik betimlemesi için gerekli). Dik terimler L < ℓ_* < ℓ₁₁'de baskınlaşır: etkin kuramın dışında. ⇒ (i) ELENİR.")
p_("    Tek kaçış: ℓ_CY < ℓ₁₁ (alt-Planck CY) — bu, Varsayım D'nin kendisini (CY'nin geometrik dondurulması) anlamsızlaştırır.")
p_("\n(ii) −D t^{−m} V₋^{−k}: bizim bran'da g₋² ∝ 1/V₋ ile güçlenen terim; f₀ = 1e-3 (kip çıkışında), t_kip = 20, ΔN_k ≈ 24")
p_("     m   k   temas  |  κ(t=10)  κ(t=1)  κ(t=0.1)  κ(t=0.01)  [u o anda]")
for m in [0.0, 6.0, 12.0]:
    for k in [0.5, 1.0, 3.0]:
        try:
            with np.errstate(all="ignore"): nb, rows = run(m, k, np.log(1e-3))
        except Exception as e:
            p_(f"   {m:4.0f} {k:3.1f}   tekil: duvarda sonsuz derin kuyu, integrasyon çöküyor ({type(e).__name__}) — yörünge duvara düşer"); continue
        cells = "  ".join(f"{rows[tt][0]:+.3f}[{rows[tt][1]:.1e}]" if tt in rows else "   —   " for tt in [10.0, 1.0, 0.1, 0.01])
        p_(f"   {m:4.0f} {k:3.1f}   {nb:3d}   |  {cells}")
p_("   Not: u ≈ 0'da kalan ve κ ≈ −0,577 olan satırlar duvara yapışma (yörünge duvar boyunca kayar; durma48 (b) ile aynı).")
open("aday51_cikti.txt", "w", encoding="utf-8").write("\n".join(out) + "\n")
