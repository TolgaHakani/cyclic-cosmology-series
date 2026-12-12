# -*- coding: utf-8 -*-
"""
zar51.py — Varsayım D ("dik çarpışma", küre zarı sezgisi) için aday kaynak sınaması.
D: son duvar temasından sonra yörünge saf −ê_T (yalnız aralık kapanır, CY hacmi donar) ⇔ κ = 0.
Aday: açık membran anlıkhali (KOST tipi), W ∝ e^{−aT} ⇒ V ≈ −D s⁻¹ t⁻³ e^{−2a t}  (e^K = 1/(s t³) çarpanı; işaret varsayıldı negatif)
Etkin diklik m_eff = −d ln|V|/d ln t = 3 + 2a t: t büyükken çok dik, t → 0'da (çarpışma) 3'e iner.
Düzen: mekanizma51 motoru; terime −2a e^{ln t} eklenir. t'nin mutlak ölçeği P kaydırmasıyla t_kip seçilerek ayarlanır.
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

def make(lnD, a):
    def grads(P, u):
        th = np.tanh(2*u/S6); lns, lnt = lnst(P, u); t = np.exp(lnt)
        l1 = -2*lns; l2 = lnD - lns - 3*lnt - 2*a*t
        L = max(l1, l2); w1 = np.exp(l1 - L); w2 = np.exp(l2 - L); W = w1 + w2
        dlns = np.array([1/s2, 1.5*th*2/S6]); dlnt = np.array([1/s2, -0.5*th*2/S6])
        return (w1*2*dlns + w2*(dlns + (3 + 2*a*t)*dlnt))/W, w2/W
    def rhs(nn, Z):
        al, y, u, P, lk = Z
        X2n = 1 + np.exp(y); X = np.sqrt(X2n)*np.array([np.cos(al), np.sin(al)]); c, _ = grads(P, u)
        return [np.sqrt(1.5)*np.exp(y)*(X[0]*c[1] - X[1]*c[0])/X2n, 2*(-3*X2n + np.sqrt(1.5)*(c @ X)), -S6*X[1], -S6*X[0], 3*X2n - 1]
    return rhs, grads

def run(t_kip, a, lnf0, u0=20.0):
    P0 = s2*(np.log(t_kip) + 0.5*lc_(2*u0/S6))            # ln t(P0,u0) = ln t_kip
    lns0, lnt0 = lnst(P0, u0)
    lnD = lnf0 + lns0 + 3*lnt0 + 2*a*t_kip - 2*lns0        # oran f₀ = D s t⁻³ e^{−2at} (tek döngüye göre)
    rhs, grads = make(lnD, a)
    def wall(nn, Z): return Z[2]
    wall.terminal = True; wall.direction = -1
    def tsmall(nn, Z): return lnst(Z[3], Z[2])[1] - np.log(1e-3)
    tsmall.terminal = True; tsmall.direction = -1
    st = [np.arctan2(e_s[1], e_s[0]), np.log(1/3), u0, P0, 0.0]; t0 = 0.0; nb = 0; seg = []
    while True:
        sol = solve_ivp(rhs, [t0, t0 + 400], st, events=[wall, tsmall], rtol=1e-10, atol=1e-12, method="LSODA", dense_output=True)
        seg.append(sol)
        if len(sol.t_events[0]) and nb < 40:
            Z = sol.y_events[0][0]; st = [-Z[0], Z[1], 1e-12, Z[3], Z[4]]; nb += 1; t0 = sol.t_events[0][0]
        else: break
    rows = {}
    for s_ in seg[1:] if len(seg) > 1 else seg:
        for x in np.linspace(s_.t[0], s_.t[-1], 4000):
            Z = s_.sol(x); lnt = lnst(Z[3], Z[2])[1]
            X = np.sqrt(1 + np.exp(Z[1]))*np.array([np.cos(Z[0]), np.sin(Z[0])]); v = -X/np.linalg.norm(X)
            k = (2/np.sqrt(3))*(v @ e_s)
            for tt in [t_kip, 10.0, 3.0, 1.0, 0.1, 0.01]:
                if tt not in rows and lnt <= np.log(tt): rows[tt] = (k, grads(Z[3], Z[2])[1])
    return nb, rows

p_("Varsayım D sınaması — açık membran anlıkhali tipi terim −D s⁻¹ t⁻³ e^{−2at}; kip çıkışında oran f₀; ΔN_k ≈ 24 (u₀ = 20)")
p_("Tablo: duvardan sonra t verilen değere indiğinde κ (ve terimin potansiyel payı).  Düzgün çarpışma: t → 0'da κ = 0.")
for a in [1.0, 2*np.pi]:
    for t_kip in [5.0, 20.0, 60.0]:
        for lnf0 in [np.log(1e-3), np.log(1e-8)]:
            nb, rows = run(t_kip, a, lnf0)
            cells = "  ".join(f"t={tt:g}: κ={rows[tt][0]:+.3f} ({rows[tt][1]:.2f})" if tt in rows else f"t={tt:g}: —" for tt in [10.0, 3.0, 1.0, 0.1, 0.01])
            p_(f"   a={a:5.2f} t_kip={t_kip:4.0f} f₀={np.exp(lnf0):.0e} temas={nb:2d} | {cells}")
open("zar51_cikti.txt", "w", encoding="utf-8").write("\n".join(out) + "\n")
