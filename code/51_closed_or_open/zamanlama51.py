# -*- coding: utf-8 -*-
"""
zamanlama51.py — FH evresinin zamanlaması. Gözlenen kipler tek döngü ölçekleme evresinde (ε ≈ 4) çıkarken FH terimi küçük
olmalı (n_s bozulmasın), çarpışmadan önce ise baskınlaşıp yönü saf −ê_T'ye çevirmeli (κ = 0), üstelik L ≫ ℓ₁₁ iken.
Düzen durma51.py ile aynı: V = −s⁻² − C t⁻⁶,  ln s = P/√2 + (3/2) ln cosh w,  ln t = P/√2 − ½ ln cosh w,  w = 2u/√6.
11B aralık uzunluğu: L = t s^{−1/3}.  FH/tek döngü oranı: f = C t⁻⁶ s² = C L⁻⁶  (yalnız L'ye bağlı!)
  ⇒ L_FH ≡ C^{1/6}: f = (L_FH/L)⁶.
Tek döngü çekicisinde (θ = 0) t sabit, s ∝ |t_zaman| ⇒ s ∝ k^{−4/3} ⇒ f ∝ e^{−(8/3) N_k}: oran kip çıkışından sonra KÜÇÜLÜR,
yani L büyür (L ∝ s^{−1/3}). FH ancak duvardan yansıdıktan sonra L tekrar küçülürken L_FH'yi geçince devreye girebilir.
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

def make(lnC):
    def grads(P, u):
        w = 2*u/S6; th = np.tanh(w); lns, lnt = lnst(P, u)
        l1 = -2*lns; l2 = lnC - 6*lnt
        Lm = max(l1, l2); w1 = np.exp(l1 - Lm); w2 = np.exp(l2 - Lm); W = w1 + w2
        dlns = np.array([1/s2, 1.5*th*2/S6]); dlnt = np.array([1/s2, -0.5*th*2/S6])
        return (w1*2*dlns + w2*6*dlnt)/W, w2/W
    # Logaritmik değişkenler (yuvarlama tabanını önler): X = |X|(cos α, sin α), |X|² = 1 + e^y, e^y = |V|/(3H²)
    #   y' = 2[−3|X|² + √(3/2) c·X],  α' = √(3/2) e^y (X₁c₂ − X₂c₁)/|X|²,  u' = −√6 X₂, P' = −√6 X₁, (ln k)' = ε − 1
    def rhs(nn, Z):
        al, y, u, P, lk = Z
        X2n = 1.0 + np.exp(y); Xm = np.sqrt(X2n); X = Xm*np.array([np.cos(al), np.sin(al)])
        c, _ = grads(P, u)
        return [np.sqrt(1.5)*np.exp(y)*(X[0]*c[1] - X[1]*c[0])/X2n, 2*(-3*X2n + np.sqrt(1.5)*(c @ X)),
                -S6*X[1], -S6*X[0], 3*X2n - 1]
    return rhs, grads

def lnL(Z): lns, lnt = lnst(Z[3], Z[2]); return lnt - lns/3
def Xof(Z): Xm = np.sqrt(1 + np.exp(Z[1])); return Xm*np.array([np.cos(Z[0]), np.sin(Z[0])])

def run(lnf0, u0, dmax=60.0, nmax=1e4):
    lns0, lnt0 = lnst(0.0, u0)
    lnC = lnf0 + 6*lnt0 - 2*lns0; lnLFH = lnC/6
    rhs, grads = make(lnC)
    def wall(nn, Z): return Z[2]
    wall.terminal = True; wall.direction = -1
    def deep(nn, Z): return lnL(Z) - (lnLFH - dmax)
    deep.terminal = True; deep.direction = -1
    st = [np.arctan2(e_s[1], e_s[0]), np.log(1/3), u0, 0.0, 0.0]     # tek döngü çekicisi: |X|² = 4/3, yön ê_s
    t0 = 0.0; nb = 0; seg = []; Nk_wall = None; lnL_wall = None; t_wall = None
    while True:
        sol = solve_ivp(rhs, [t0, nmax], st, events=[wall, deep], rtol=1e-10, atol=1e-12, method="LSODA", dense_output=True)
        seg.append(sol)
        if len(sol.t_events[0]) and nb < 50:
            Z = sol.y_events[0][0]
            if Nk_wall is None: Nk_wall = Z[4]; lnL_wall = lnL(Z); t_wall = sol.t_events[0][0]
            st = [-Z[0], Z[1], 1e-12, Z[3], Z[4]]; nb += 1; t0 = sol.t_events[0][0]
        else:
            reached = len(sol.t_events[1]) > 0; break
    ts = np.concatenate([np.linspace(s.t[0], s.t[-1], 6000) for s in seg])
    Y = np.concatenate([s.sol(np.linspace(s.t[0], s.t[-1], 6000)) for s in seg], axis=1)
    lL = np.array([lnL(Y[:, i]) for i in range(Y.shape[1])])
    def kap_at(d):
        idx = np.where((ts > (t_wall if t_wall is not None else 0)) & (lL <= lnLFH - d))[0]
        if not len(idx): return None
        Z = Y[:, idx[0]]; X = Xof(Z); v = -X/np.linalg.norm(X)
        return np.sqrt(2/3)*s2*(v @ e_s), 3*(X @ X), Z[4]
    return dict(lnC=lnC, lnLFH=lnLFH, Nk_wall=Nk_wall, lnL_wall=lnL_wall, nb=nb, reached=reached,
                lnL0=lnL([0, 0, u0, 0.0, 0]), kap_at=kap_at, Nk_end=Y[4, -1], ts=ts, Y=Y, lL=lL, t_wall=t_wall)

# --- (1) n_s'ye etki: kip çıkışında f küçükken yerel ε
p_("(1) Kip çıkışında FH payı f ile yerel çekici eğimi: ε_eff = ½|∇ln|V||², Δn_s ≈ (4/3)·Δn = Δε/3 (n = √ε; Makale 48 eğim formülü n_s−1 = 2n(n−2)/(n²−1), dn_s/dn = 4/3 at n = 2)")
for f in [1e-2, 1e-3, 1e-4, 1e-5]:
    w = f/(1 + f); c = (1 - w)*2*np.array([1/s2, 1.5*2/S6]) + w*6*np.array([1/s2, -0.5*2/S6])
    de = 0.5*(c @ c) - 4.0
    p_(f"   f = {f:.0e}: Δε = {de:+.3e},  Δn_s ≈ {de/3:+.2e};  CMB penceresinde (ΔN_k ≈ 7) f {np.exp(-8/3*7):.1e} kat düşer → koşu dn_s/dlnk ≈ {(8/3)*de/3:+.1e}")
p_("   ⇒ Planck σ(n_s) ≈ 0,004'e göre f(kip çıkışı) ≲ 1e-3 yeterli; aşağıda f₀ = 1e-3 … 1e-8 taranıyor.")

# --- (2) Çarpışma: f₀ ve kip çıkışından duvara kadar e-kat sayısı
p_("\n(2) Kip çıkışında (başlangıç) f₀, oradan duvara ΔN_k; sonra duvardan yansıma ve L küçülürken FH devralması.")
p_("    Ölçek: L_FH = FH = tek döngü olduğu aralık uzunluğu. 'L_FH/e^d' noktalarında κ (düzgün çarpışma: κ = 0).")
p_("    u₀   ln f₀   ΔN_k(duvar)  ln(L_duvar/L_FH)  ln(L₀/L_FH)  temas  |  κ @ L_FH   @ e⁻²·L_FH   @ e⁻⁵   @ e⁻¹⁰   @ e⁻²⁰   @ e⁻⁴⁰")
rows = []
for u0 in [20.0, 35.0, 50.0]:
    for lnf0 in np.log([1e-3, 1e-5, 1e-8]):
        r = run(lnf0, u0)
        ks = []
        for d in [0, 2, 5, 10, 20, 40]:
            k = r["kap_at"](d); ks.append(f"{k[0]:+.4f}" if k else "   —   ")
        rows.append((u0, lnf0, r))
        p_(f"   {u0:4.0f}  {lnf0:6.2f}   {r['Nk_wall']:8.2f}      {r['lnL_wall'] - r['lnLFH']:8.3f}        {r['lnL0'] - r['lnLFH']:7.3f}     {r['nb']:3d}  |  " + "  ".join(ks))
p_("\n(3) Geri dönüş (relaksasyon) uzunluğu: |κ| < 0,02 (gözlemsel kinasyon ölçeği 0,0215) için L_FH'nin altında gereken Δ ln L")
for u0, lnf0, r in rows:
    need = None
    for d in np.arange(0, 60.01, 0.05):
        k = r["kap_at"](d)
        if k and abs(k[0]) < 0.02:
            # kalıcı mı?
            if all((r["kap_at"](dd) is None) or abs(r["kap_at"](dd)[0]) < 0.02 for dd in np.arange(d, min(d + 5, 60), 0.5)):
                need = d; break
    p_(f"   u₀ = {u0:4.0f}, f₀ = {np.exp(lnf0):.0e}: Δ ln L = {need if need is None else round(need, 2)}  (L_son/L_FH = {np.exp(-need) if need is not None else float('nan'):.3f})")
open("zamanlama51_cikti.txt", "w", encoding="utf-8").write("\n".join(out) + "\n")

# --- (4) gereken toplam hiyerarşi ΔN_k'ye göre ve (5) e-kat bütçesi (f₀ = 1e-3)
def _need(r, dmax=70):
    for d in np.arange(0, dmax + 0.01, 0.05):
        k = r["kap_at"](d)
        if k and abs(k[0]) < 0.02 and all((r["kap_at"](dd) is None) or abs(r["kap_at"](dd)[0]) < 0.02 for dd in np.arange(d, min(d + 5, dmax), 0.5)):
            return d, k
    return None, None
res = []; lines5 = []
for u0 in [6.0, 8.0, 10.0, 14.0, 20.0, 28.0, 35.0, 42.0, 50.0]:
    r = run(np.log(1e-3), u0, dmax=70)
    need, k = _need(r)
    tot = (r['lnL0'] - r['lnLFH']) + (need if need is not None else np.nan)
    res.append((u0, r['Nk_wall'], tot))
    if k is not None: lines5.append(f"   {r['Nk_wall']:6.2f}        {k[2]:7.2f}          {k[2] - r['Nk_wall']:7.2f}")
a = np.array([(x[1], x[2]) for x in res if np.isfinite(x[2])]); pf = np.polyfit(a[:, 0], a[:, 1], 1)
with open("zamanlama51_cikti.txt", "a", encoding="utf-8") as fh:
    fh.write("\n(4) f₀ = 1e-3; gereken toplam hiyerarşi L_kip/L_rel (|κ| < 0,02 olduğu L):\n" + "\n".join(f"   ΔN_k = {x[1]:6.2f}: ln(L_kip/L_rel) = {x[2]:6.2f}  (×{np.exp(x[2]):.2e})" for x in res)
             + f"\n   uyum: ≈ {pf[0]:.3f}·ΔN_k + {pf[1]:.2f}\n   Kontrol: durma51'deki ln C = −200 satırındaki κ = +0,483 yuvarlama tabanı kaynaklıydı; logaritmik değişkenlerle κ = 0 (ln C = −300'de L_FH e⁻⁶⁰'a kadar devralma yok).\n")
    fh.write("\n(5) e-kat (k) bütçesi: ΔN_k(duvar), N_k(kip çıkışı→κ≈0), N_k(duvar→κ≈0)\n" + "\n".join(lines5) + "\n")
lns0_, lnt0_ = lnst(0.0, 28.0)
with open("zamanlama51_cikti.txt", "a", encoding="utf-8") as fh:
    fh.write("\n(6) durma51 düzeniyle (u₀ = 28) logaritmik değişkenli denetim:\n")
    for lnC in [-120.0, -200.0, -300.0]:
        r = run(lnC - 6*lnt0_ + 2*lns0_, 28.0, dmax=80); k = r["kap_at"](60)
        fh.write(f"   ln C = {lnC}: κ (L_FH e^-60'ta) = {k[0]:+.4f}, ε = {k[1]:.2f}, temas {r['nb']}\n")
