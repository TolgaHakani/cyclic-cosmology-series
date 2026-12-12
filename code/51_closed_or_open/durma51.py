# -*- coding: utf-8 -*-
"""
durma51.py — H48 ikinci zayıf halka: ince ayarsız düzgün çarpışma. Fabinger–Hořava (hep-th/0002073) brane Casimir terimi eklenir.
Makale 48 (durma48.py) düzeni: kanonik LMT yarı düzlemi (P, u), duvar u = 0;
    ln s = P/√2 + (3/2) ln cosh w,  ln t = P/√2 − ½ ln cosh w,  w = 2u/√6.
Potansiyel:  V = −s⁻²  −  C t⁻⁶
    s⁻² : Scherk–Schwarz tek döngü (Makale 48);  t⁻⁶ : FH Casimir, 5B rejimi, 4B Einstein çerçevesi (bizim indirgememiz:
          Ẽ ∝ −L⁻⁴ (5B), M_P² ∝ s L, L = t s^{−1/3} ⇒ V ∝ −t⁻⁶; işaret çekici, FH eş. 2.12–2.17).
Özerk denklemler (durma48 ile aynı, ama c_i = −∂_i ln|V| toplam potansiyelden yerel hesaplanır; birden çok terim için tamdır):
    X_i' = −X_i(ε − 3) + √(3/2) c_i (X² − 1),  ε = 3X²,  u' = −√6 X_2,  P' = −√6 X_1.
Düzgün LMT çarpışması: duvardan son yansımadan sonra saf −ê_T hareketi (CY hacmi sabit) ⇔ κ = 0, V_CY ∝ |t|^{−κ}.
"""
import numpy as np
from scipy.integrate import solve_ivp
out = []
def p_(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); out.append(s)
S6 = np.sqrt(6.0); s2 = np.sqrt(2.0)
e_s = np.array([0.5, np.sqrt(3)/2]); e_T = np.array([np.sqrt(3)/2, -0.5])

def make(lnC, m=6.0):
    def grads(P, u):
        w = 2*u/S6; aw = abs(w); lc = aw + np.log1p(np.exp(-2*aw)) - np.log(2.0); th = np.tanh(w)
        lns = P/s2 + 1.5*lc; lnt = P/s2 - 0.5*lc
        # terimlerin logaritmaları (ikisi de negatif potansiyel): ln|V1| = −2 ln s ; ln|V2| = lnC − m ln t
        l1 = -2*lns; l2 = lnC - m*lnt
        L = max(l1, l2); w1 = np.exp(l1 - L); w2 = np.exp(l2 - L); W = w1 + w2
        dlns = np.array([1/s2, 1.5*th*2/S6]); dlnt = np.array([1/s2, -0.5*th*2/S6])
        c = (w1*2*dlns + w2*m*dlnt)/W           # c = −∇ ln|V|
        return c, w2/W
    def rhs(nn, y):
        X1, X2, u, P, lnk = y
        eps = 3*(X1*X1 + X2*X2); Y2 = X1*X1 + X2*X2 - 1.0
        c, _ = grads(P, u)
        return [-X1*(eps - 3) + np.sqrt(1.5)*c[0]*Y2, -X2*(eps - 3) + np.sqrt(1.5)*c[1]*Y2, -S6*X2, -S6*X1, eps - 1]
    return rhs, grads

def wall(nn, y): return y[2]
wall.terminal = True; wall.direction = -1
def far(nn, y): return y[2] - 60.0
far.terminal = True; far.direction = 1

def evolve(lnC, u0=28.0, P0=0.0, nmax=4000.0, m=6.0):
    rhs, grads = make(lnC, m)
    X0 = 2*s2/S6
    st = [X0*e_s[0], X0*e_s[1], u0, P0, 0.0]          # tek döngü dilaton çekicisinde başla (θ = 0), Makale 48 ile aynı
    nb = 0; th_first = None; frac_first = None
    t_end = 0.0
    while True:
        sol = solve_ivp(rhs, [t_end, nmax], st, events=[wall, far], rtol=1e-10, atol=1e-12, method="LSODA")
        if len(sol.t_events[0]) and nb < 30:
            X1, X2, u, P, lk = sol.y_events[0][0]
            if th_first is None:
                th_first = 60 - np.degrees(np.arctan2(X2, X1)); frac_first = grads(P, 0.0)[1]
            st = [X1, -X2, 1e-12, P, lk]; nb += 1; t_end = sol.t_events[0][0]
        else:
            X1f, X2f, uf, Pf, lkf = sol.y[:, -1]; break
    v = np.array([-X1f, -X2f]); v = v/np.linalg.norm(v)
    kap = np.sqrt(2/3)*s2*(v @ e_s)
    return dict(th=th_first, fr=frac_first, nb=nb, kap=kap, vs=v @ e_s, vT=v @ e_T, Pf=Pf, uf=uf,
                eps=3*(X1f**2 + X2f**2), frac_end=grads(Pf, uf)[1])

p_("V = −s⁻² − C t⁻⁶.  Başlangıç: tek döngü çekicisi, u = 28, P = 0 (Makale 48 ile aynı).  Son durum: ε, son yön, κ.")
p_("   ln C     ilk varış θ    varışta FH payı    duvar teması    son ê_s    son ê_T     κ        ε_son    FH payı (son)")
res = []
for lnC in [-200, -120, -80, -60, -40, -30, -20, -10, 0, 10, 20, 40]:
    r = evolve(float(lnC))
    res.append((lnC, r))
    th = f"{r['th']:8.3f}°" if r['th'] is not None else "   yok   "
    fr = f"{r['fr']:.2e}" if r['fr'] is not None else "   —    "
    p_(f"   {lnC:5d}     {th}        {fr}          {r['nb']:3d}        {r['vs']:+.4f}   {r['vT']:+.4f}   {r['kap']:+.4f}   {r['eps']:7.3f}     {r['frac_end']:.3f}")
p_("\nÜs sağlamlığı: V = −s⁻² − C t⁻ᵐ (yalnız t'ye bağlı terim; ekpirotik ölçekleme için m√(2/3) > √6 ⇔ m > 3)")
p_("   m     ln C    ilk varış θ    duvar teması    son ê_s    son ê_T     κ        ε_son")
for m in [2.0, 3.0, 4.0, 6.0, 8.0, 12.0]:
    for lnC in [-60.0, 0.0, 20.0]:
        r = evolve(lnC, m=m)
        th = f"{r['th']:8.3f}°" if r['th'] is not None else "   yok   "
        p_(f"  {m:4.1f}   {lnC:5.0f}     {th}        {r['nb']:3d}        {r['vs']:+.4f}   {r['vT']:+.4f}   {r['kap']:+.4f}   {r['eps']:7.3f}")
p_("\n11B rejimi (CY ≫ L): V_FH ∝ −s³ t⁻¹² (s'ye de bağlı).  Genel terim −C s^{−n2} t^{−m}:")
def evolve2(lnC, n2, m, u0=28.0, P0=0.0, nmax=4000.0):
    def grads(P, u):
        w = 2*u/S6; aw = abs(w); lc = aw + np.log1p(np.exp(-2*aw)) - np.log(2.0); th = np.tanh(w)
        lns = P/s2 + 1.5*lc; lnt = P/s2 - 0.5*lc
        l1 = -2*lns; l2 = lnC - n2*lns - m*lnt
        L = max(l1, l2); w1 = np.exp(l1 - L); w2 = np.exp(l2 - L); W = w1 + w2
        dlns = np.array([1/s2, 1.5*th*2/S6]); dlnt = np.array([1/s2, -0.5*th*2/S6])
        return (w1*2*dlns + w2*(n2*dlns + m*dlnt))/W, w2/W
    def rhs(nn, y):
        X1, X2, u, P, lnk = y
        eps = 3*(X1*X1 + X2*X2); Y2 = X1*X1 + X2*X2 - 1.0; c, _ = grads(P, u)
        return [-X1*(eps - 3) + np.sqrt(1.5)*c[0]*Y2, -X2*(eps - 3) + np.sqrt(1.5)*c[1]*Y2, -S6*X2, -S6*X1, eps - 1]
    X0 = 2*s2/S6; st = [X0*e_s[0], X0*e_s[1], u0, P0, 0.0]; nb = 0; t_end = 0.0; thf = None
    while True:
        sol = solve_ivp(rhs, [t_end, nmax], st, events=[wall, far], rtol=1e-10, atol=1e-12, method="LSODA")
        if len(sol.t_events[0]) and nb < 30:
            X1, X2, u, P, lk = sol.y_events[0][0]
            if thf is None: thf = 60 - np.degrees(np.arctan2(X2, X1))
            st = [X1, -X2, 1e-12, P, lk]; nb += 1; t_end = sol.t_events[0][0]
        else:
            X1f, X2f = sol.y[0, -1], sol.y[1, -1]; break
    v = -np.array([X1f, X2f]); v /= np.linalg.norm(v)
    return thf, nb, v @ e_s, v @ e_T, np.sqrt(2/3)*s2*(v @ e_s), 3*(X1f**2 + X2f**2)
for n2, m in [(-3.0, 12.0), (0.0, 6.0), (-1.0, 6.0), (1.0, 6.0)]:
    for lnC in [-40.0, 0.0]:
        thf, nb, vs, vT, kap, eps = evolve2(lnC, n2, m)
        th = f"{thf:8.3f}°" if thf is not None else "   yok   "
        p_(f"   s^{-n2:+.0f} t^{-m:.0f}, ln C = {lnC:5.0f}: ilk varış {th}, temas {nb}, son ê_s {vs:+.4f}, ê_T {vT:+.4f}, κ = {kap:+.4f}, ε = {eps:.2f}")
p_("\nKarşılaştırma (Makale 48, FH terimi yok): tek döngü θ_varış = 4,117°, κ = +0,483; düzgün çarpışma κ = 0 (saf −ê_T: son ê_s = 0).")
p_("Not: FH ifadesi büyük L (L ≫ ℓ₁₁) için geçerlidir; çarpışmaya çok yakın bölgede kesilmesi gerekir. Sonuç, FH baskınlığının L ≫ ℓ₁₁")
p_("iken başlayıp başlamadığına bağlıdır.")
p_("Düzeltme notu: ln C = −200 satırındaki κ = +0,483 sayısal bir yapaydır (X² − 1 yuvarlama tabanı); logaritmik değişkenlerle κ = 0")
p_("(zamanlama51 (6)). Ayrıca ln C ≥ −120 koşuları kip çıkışında FH baskın başlar (f₀ ≈ e^{13} ve üstü), n_s ile çelişir; bkz. zamanlama51.")
open("durma51_cikti.txt", "w", encoding="utf-8").write("\n".join(out) + "\n")
