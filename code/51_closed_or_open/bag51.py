# -*- coding: utf-8 -*-
"""
bag51.py — Madde 4 sınaması: H48 yaratılış dalında n_s ile çarpışma üssü κ arasında bağ kurulabilir mi?
Genel aksiyon eğimi (b = 2√2, ε ve dilaton yönünden θ açısıyla giden ölçekleme evresi; z = a e^{−bφ_s/2}):
    p = (1 − 2√ε cos θ)/(ε − 1),  n_s − 1 = 3 − |2p − 1|
  Denetim: ε = 3 ⇒ n_s = 4 − 2√3 cos θ (kinasyon, Makale 48); θ = 0, ε = n² ⇒ 2c(c−b)/(c²−2), c = √2 n.
Eğik çekici: V = −s^{−n} t^{−m} ⇒ ε = n² + m²/3, tan θ = m/(√3 n).  Kırmızı eğim n_s = 0,9682 ⇒ tek parametreli aile θ ∈ [0, 28,93°].
Her aile üyesi için: çekicide başla (u₀ = 28), duvara var, yansı, κ'yı oku (t → küçük). Yaratılış eğer ağırlığı: Re S_E ∝ cos[πε/(ε−1)].
"""
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
out = []
def p_(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); out.append(s)
S6 = np.sqrt(6.0); s2 = np.sqrt(2.0)
e_s = np.array([0.5, np.sqrt(3)/2]); e_T = np.array([np.sqrt(3)/2, -0.5])
def lc_(w): aw = abs(w); return aw + np.log1p(np.exp(-2*aw)) - np.log(2.0)
def lnst(P, u):
    lc = lc_(2*u/S6); return P/s2 + 1.5*lc, P/s2 - 0.5*lc
def ns_of(eps, th):
    p = (1 - 2*np.sqrt(eps)*np.cos(th))/(eps - 1); return 1 + 3 - abs(2*p - 1)
NS = 0.9682
p_("(0) Formül denetimi: ε=3, θ=28,931° → n_s = %.4f (beklenen 0,9682);  ε=3,9070, θ=0 → n_s = %.4f;  ε=4, θ=0 → %.4f"
   % (ns_of(3.0, np.radians(28.931)), ns_of(1.97662**2, 0.0), ns_of(4.0, 0.0)))
p_("    Ölçek değişmez eğri: cos θ = √ε/2 (ε=4: 0°, ε=3: 30°).  Kırmızı eğim ailesi (n_s = 0,9682):")

def run(n, m, u0=28.0):
    def grads(P, u):
        th = np.tanh(2*u/S6)
        return n*np.array([1/s2, 1.5*th*2/S6]) + m*np.array([1/s2, -0.5*th*2/S6])
    def rhs(nn, Z):
        al, y, u, P, lk = Z
        X2n = 1 + np.exp(y); X = np.sqrt(X2n)*np.array([np.cos(al), np.sin(al)]); c = grads(P, u)
        return [np.sqrt(1.5)*np.exp(y)*(X[0]*c[1] - X[1]*c[0])/X2n, 2*(-3*X2n + np.sqrt(1.5)*(c @ X)), -S6*X[1], -S6*X[0], 3*X2n - 1]
    c0 = grads(0.0, u0); eps0 = 0.5*(c0 @ c0)
    st = [np.arctan2(c0[1], c0[0]), np.log(eps0/3 - 1), u0, 0.0, 0.0]   # çekici: X ∥ c, |X|² = ε/3
    def wall(nn, Z): return Z[2]
    wall.terminal = True; wall.direction = -1
    def tsmall(nn, Z): return lnst(Z[3], Z[2])[1] - (lnst(0.0, u0)[1] - 80)
    tsmall.terminal = True; tsmall.direction = -1
    t0 = 0.0; nb = 0; tharr = None
    while True:
        sol = solve_ivp(rhs, [t0, t0 + 600], st, events=[wall, tsmall], rtol=1e-10, atol=1e-12, method="LSODA")
        if len(sol.t_events[0]) and nb < 60:
            Z = sol.y_events[0][0]
            if tharr is None:
                X = np.array([np.cos(Z[0]), np.sin(Z[0])]); tharr = 60 - np.degrees(np.arctan2(X[1], X[0]))
            st = [-Z[0], Z[1], 1e-12, Z[3], Z[4]]; nb += 1; t0 = sol.t_events[0][0]
        else:
            Z = sol.y[:, -1]; break
    X = np.sqrt(1 + np.exp(Z[1]))*np.array([np.cos(Z[0]), np.sin(Z[0])]); v = -X/np.linalg.norm(X)
    return tharr, nb, (2/np.sqrt(3))*(v @ e_s), 3*(X @ X)

p_("   θ_çekici   ε        n       m      θ_varış   temas    κ_son     ε_son   (2/3)(1−n_s)   cos[πε/(ε−1)] (yaratılış: <0 gerekli)")
rows = []
for thd in [0.0, 5.0, 10.0, 15.0, 20.0, 24.0, 27.0, 28.0, 28.5, 28.8, 28.9]:
    th = np.radians(thd)
    f = lambda eps: ns_of(eps, th) - NS
    eps = brentq(f, 3.0 + 1e-9, 4.5)
    n = np.sqrt(eps)*np.cos(th); m = np.sqrt(3)*n*np.tan(th)
    tharr, nb, kap, epsf = run(n, m)
    w = np.cos(np.pi*eps/(eps - 1))
    rows.append((thd, eps, kap, w))
    p_(f"   {thd:6.2f}°  {eps:6.4f}  {n:6.4f}  {m:6.4f}   {tharr:7.3f}°   {nb:3d}    {kap:+.4f}   {epsf:6.2f}      {(2/3)*(1 - NS):.4f}        {w:+.4f}")
p_("\nNot: θ_çekici → 28,93° iken ε → 3 (kinasyon sınırı); yaratılış eğer ağırlığı cos[πε/(ε−1)] → 0 (ε = 3'te sıfır).")
open("bag51_cikti.txt", "w", encoding="utf-8").write("\n".join(out) + "\n")
