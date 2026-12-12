# -*- coding: utf-8 -*-
"""
mekanizma51.py — (a) Kinasyon darboğazını aşacak mekanizma arayışı.
Düzen: durma51/zamanlama51 (LMT yarı düzlemi, duvar u = 0, logaritmik değişkenler: X = |X|(cos α, sin α), |X|² = 1 + e^y).
Genel potansiyel: V = −Σ_i D_i s^{−n_i} t^{−m_i} e^{−a_i ζ(u)},  ζ = V_-/V_+ = tanh^{3/2}(2u/√6)
   (ζ: bizim (negatif gerilimli) bran'daki CY hacminin pozitif brandakine oranı; duvarda 0. e^{−aζ} = bizim bran'da güçlü
    bağlaşımda açılan, duvara yerelleşmiş terim modeli — ör. gaugino yoğuşması, Λ⁴ ∝ e^{−a·(1/g²)}.)
Birinci terim her zaman tek döngü −s⁻² (D=1, n=2, m=0, a=0).
Kip çıkışı: u = u₀ (duvardan ΔN_k ≈ 1,22 u₀ e-kat önce), tek döngü çekicisinde.
Düzgün çarpışma: son yön saf −ê_T ⇔ κ = 0 (κ = (2/√3)·(v·ê_s)).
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
def zeta(u):
    w = 2*abs(u)/S6; th = np.tanh(w); return th**1.5, 1.5*np.sqrt(max(th, 0.0))*(1 - th*th)*2/S6

def make(terms):
    T = np.array(terms, float)        # sütunlar: lnD, n, m, a
    def grads(P, u):
        w = 2*u/S6; th = np.tanh(w); lns, lnt = lnst(P, u); z, dz = zeta(u)
        l = T[:, 0] - T[:, 1]*lns - T[:, 2]*lnt - T[:, 3]*z
        wt = np.exp(l - l.max()); wt /= wt.sum()
        dlns = np.array([1/s2, 1.5*th*2/S6]); dlnt = np.array([1/s2, -0.5*th*2/S6]); dzv = np.array([0.0, dz])
        c = sum(wt[i]*(T[i, 1]*dlns + T[i, 2]*dlnt + T[i, 3]*dzv) for i in range(len(T)))
        return c, wt
    def rhs(nn, Z):
        al, y, u, P, lk = Z
        X2n = 1.0 + np.exp(y); X = np.sqrt(X2n)*np.array([np.cos(al), np.sin(al)]); c, _ = grads(P, u)
        return [np.sqrt(1.5)*np.exp(y)*(X[0]*c[1] - X[1]*c[0])/X2n, 2*(-3*X2n + np.sqrt(1.5)*(c @ X)),
                -S6*X[1], -S6*X[0], 3*X2n - 1]
    return rhs, grads

def evolve(terms, u0, nmax=150.0, ufar=90.0, maxb=40):
    rhs, grads = make(terms)
    def wall(nn, Z): return Z[2]
    wall.terminal = True; wall.direction = -1
    def far(nn, Z): return Z[2] - ufar
    far.terminal = True; far.direction = 1
    st = [np.arctan2(e_s[1], e_s[0]), np.log(1/3), u0, 0.0, 0.0]
    t0 = 0.0; nb = 0; Nk_w = None
    while True:
        sol = solve_ivp(rhs, [t0, nmax], st, events=[wall, far], rtol=1e-9, atol=1e-11, method="LSODA")
        if sol.status == -1: return dict(kap=np.nan, eps=np.nan, nb=nb, Nk_w=Nk_w, stuck=True)
        if len(sol.t_events[0]) and nb < maxb:
            Z = sol.y_events[0][0]
            if Nk_w is None: Nk_w = Z[4]
            st = [-Z[0], Z[1], 1e-12, Z[3], Z[4]]; nb += 1; t0 = sol.t_events[0][0]
        else:
            Z = sol.y[:, -1]; break
    X = np.sqrt(1 + np.exp(Z[1]))*np.array([np.cos(Z[0]), np.sin(Z[0])]); v = -X/np.linalg.norm(X)
    return dict(kap=(2/np.sqrt(3))*(v @ e_s), eps=3*(X @ X), nb=nb, Nk_w=Nk_w, stuck=nb >= maxb)

# (1) Genel eksiklik
p_("(1) Genel önerme: s'den bağımsız HER terim −D t^{−m} için oran f = D t^{−m} s² ve tek döngü çekicisinde t sabit, s ∝ k^{−4/3}")
p_("    ⇒ f ∝ e^{−(8/3)N_k}, m'den bağımsız. Düzgün çarpışma için gereken s-bağımsızlık ile kip çıkışında küçüklük birlikte, duvara")
p_("    varışta f'nin e^{−(8/3)ΔN_k} kadar ezilmesini zorunlu kılar. Darboğaz FH'ye özgü değil.")

# (2) m'ye bağlılık: s-bağımsız t^{−m}, f₀ = 1e-3, κ < 0,02'ye kadar gereken hiyerarşi
p_("\n(2) Daha dik s-bağımsız terim (−D t^{−m}) kinasyondan daha hızlı toparlanır mı? f₀ = 1e-3; ölçü: son κ, ve FH'nin başladığı yer için")
p_("    gereken toplam ln(L_kip/L_son) (L = t s^{−1/3}); burada κ'yı u = 90'da (duvardan uzak) okuyoruz.")
def need_hier(m, u0):
    lns0, lnt0 = lnst(0.0, u0); lnD = np.log(1e-3) + m*lnt0 - 2*lns0
    rhs, grads = make([[0, 2, 0, 0], [lnD, 0, m, 0]])
    def wall(nn, Z): return Z[2]
    wall.terminal = True; wall.direction = -1
    st = [np.arctan2(e_s[1], e_s[0]), np.log(1/3), u0, 0.0, 0.0]; t0 = 0.0; seg = []; tw = None
    for _ in range(60):
        sol = solve_ivp(rhs, [t0, t0 + 300], st, events=[wall], rtol=1e-10, atol=1e-12, method="LSODA", dense_output=True)
        seg.append(sol)
        if len(sol.t_events[0]):
            Z = sol.y_events[0][0]; tw = tw or sol.t_events[0][0]; st = [-Z[0], Z[1], 1e-12, Z[3], Z[4]]; t0 = sol.t_events[0][0]
        else: break
    lnL0 = lnt0 - lns0/3
    for s_ in seg:
        tt = np.linspace(s_.t[0], s_.t[-1], 20000)
        for x in tt:
            if tw is None or x <= tw: continue
            Z = s_.sol(x); X = np.sqrt(1 + np.exp(Z[1]))*np.array([np.cos(Z[0]), np.sin(Z[0])]); v = -X/np.linalg.norm(X)
            if abs((2/np.sqrt(3))*(v @ e_s)) < 0.02:
                lns, lnt = lnst(Z[3], Z[2]); return lnL0 - (lnt - lns/3), Z[4]
    return None, None
p_("     m     ΔN_k=12: ln hiy. (N_k)     ΔN_k=24          ΔN_k=43")
for m in [4.0, 6.0, 9.0, 12.0, 18.0, 30.0]:
    cells = []
    for u0 in [10.0, 20.0, 35.0]:
        h, nk = need_hier(m, u0); cells.append(f"{h:6.2f} ({nk:5.1f})" if h is not None else "   —        ")
    p_(f"   {m:4.0f}     " + "     ".join(cells))

# (3) İzleyen terim: −D s⁻² t^{−m}: oran sabit kalır ama s'ye bağlı → κ ≠ 0
p_("\n(3) Tek döngüyü izleyen terim −D s⁻² t^{−m} (oran kip çıkışından beri sabit, ezilme yok). Çekici yönde κ = (2/√3)·2√2/√(8 + 2m²/3):")
for m in [6, 12, 30, 100, 175, 300]:
    p_(f"   m = {m:4d}: κ_analitik = {(2/np.sqrt(3))*2*s2/np.sqrt(8 + 2*m*m/3):.4f}" + ("" if m > 50 else
       f",  sayısal (D = 1e-3, u₀ = 20): κ = {evolve([[0, 2, 0, 0], [np.log(1e-3), 2, m, 0]], 20.0)['kap']:+.4f}"))
p_("   |κ| < 0,02 için m > ~200 gerekir: t'de neredeyse sert duvar (Makale 48'deki q = 175 duvarının eşi) — ve f₀ = D·t^{−m} kip")
p_("   çıkışında küçük olmalı; tek başına doğal değil.")

# (4) Duvara yerelleşmiş terim (bizim bran'da güçlü bağlaşımda açılan): −D s^{−n} t^{−m} e^{−aζ}
p_("\n(4) Duvara yerelleşmiş terim −D s^{−n} t^{−m} e^{−aζ}. Kip çıkışında (ζ ≈ 1) bastırılmış; duvarda tam açık. ΔN_k ≈ 24 (u₀ = 20).")
p_("    ln D, kip çıkışındaki oran 1e-3·e^o olacak biçimde o ∈ [−80, 0] taranır (n_s güvenli bölge); ince ayar ölçüsü: |κ|<0,02 genişliği.")
SET4 = globals().get("SET4", [(0, 6, 5), (0, 6, 20), (0, 12, 20), (2, 6, 20), (3, 0, 20), (2, 0, 20)])
lns0, lnt0 = lnst(0.0, 20.0); z0 = zeta(20.0)[0]
for n, m, a in SET4:
    lnDsafe = np.log(1e-3) + n*lns0 + m*lnt0 + a*z0 - 2*lns0     # kip çıkışında oran = 1e-3
    offs = np.arange(-80.0, 0.01, 1.0); ks = []; nst = 0
    for o in offs:
        r = evolve([[0, 2, 0, 0], [lnDsafe + o, n, m, a]], 20.0)
        if r["stuck"]: nst += 1
        ks.append(np.nan if r["stuck"] else r["kap"])
    ks = np.array(ks); good = np.abs(ks) < 0.02
    i = np.nanargmin(np.abs(ks)) if np.any(np.isfinite(ks)) else None
    best = f"{ks[i]:+.4f} (oran₀ = 1e-3·e^{offs[i]:.0f})" if i is not None else "—"
    p_(f"   n={n} m={m:2d} a={a:2d}: |κ|<0,02 olan ln D genişliği = {np.sum(good):.0f} (80 içinde);  en iyi {best};  duvara yapışma {nst}/{len(offs)}")
    p_("        κ(oran₀ = 1e-3·e^o): " + "  ".join(f"o={o:.0f}:{k:+.3f}" for o, k in zip(offs[::10], ks[::10])))
p_("\nNOT (4. bölüm): κ burada u ≈ 90'da (duvardan uzakta) okunur. n = 0 satırlarındaki κ = 0, duvar çarpanının (e^{−aζ}) etkisi değildir:")
p_("duvardan uzaklaşınca ζ → 1 olur ve terim düz FH'ye döner; a = 0 da aynı sonucu verir ve oraya varış zamanlama51'deki büyük L küçülmesini")
p_("gerektirir. Bu sütun hiyerarşiyi ölçmez. Bu ζ modeliyle duvara yerelleşmiş terim darboğazı çözmez (yalnız duvarda e^{a} kadar güçlenir);")
p_("n = 2 izleyici terim duvara yapıştırır (κ = −0,577; durma48 (b)). (3,0,20) satırı hiyerarşi ölçüsüyle yeniden sınanmamıştır.")
open("mekanizma51_cikti.txt", "w", encoding="utf-8").write("\n".join(out) + "\n")
