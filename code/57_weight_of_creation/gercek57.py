# -*- coding: utf-8 -*-
"""gercek57.py — Sınırsızlık ağırlığı, GERÇEK sınır verisinde.
Ölçekleme: φ → φ + Δ, a → a e^{cΔ/2}, τ → τ e^{cΔ/2} (Δ karmaşık) eylemi e^{cΔ} ile çarpar.  Başvuru eyerinde (|V_SP| = 1) karmaşık τ̂ noktası,
Im Δ = −Im φ̂ ile gerçek (b, χ) verisine karşılık gelir; koşul: Im[ln â − (c/2) φ̂] = 0  (C eğrisi).  O noktada
   Re S_E = e^{cΔ_R} w,   w = Re[e^{−i c Im φ̂} Ŝ_E(τ̂)],   χ = Re φ̂ + Δ_R.
w(ξ)'nin geç zaman sınırı ağırlığın işaretini ve büyüklüğünü verir (Re S_E, ∇S_R akış çizgileri boyunca tam korunur).
Yöntem: s ≤ 16 için tam eyerden gerçek x kaymasıyla doğrudan integrasyon; s > 16 için indirgenmiş akış (s1 = 15) + x'te ikinci mertebe Taylor.
İndirgenmiş akışla s ≳ 300'deki yavaş kayma sayısaldır (başlangıç s1'e bağlıdır; agirlik57.py)."""
import numpy as np, sympy as sp, os, runpy
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
here = os.path.dirname(os.path.abspath(__file__)) if "__file__" in globals() else "."
A = runpy.run_path(os.path.join(here, "eylem57.py"), run_name="lib"); E = runpy.run_path(os.path.join(here, "eyer55.py"), run_name="lib"); P4 = 4*np.pi**2; out = []; tab = []
def p_(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); out.append(s)
for eps in (3.00108, 3.00181, 3.0, 3.05, 2.95):
    c, tc, Vsp, sol = A["saddle"](eps, 0.9824 - 0.9810j); f = A["make"](c)
    p_(f"== ε = {eps}")
    ex = {}
    for s in (4.0, 6.0, 8.0, 10.0, 12.0, 14.0, 16.0):
        yL = sol(s); t = np.exp(-s)
        def at(y_):
            return A["seg"](f, yL, 0.0, y_*t) if y_ != 0 else yL
        g = lambda y_: (np.log(at(y_)[0]) - 0.5*c*at(y_)[2]).imag
        try: y0 = brentq(g, -0.9, 0.9, xtol=1e-13)
        except ValueError: p_(f"   s = {s:.0f}: kök yok ({g(-0.9):+.3f}, {g(0.9):+.3f})"); continue
        a, ap, ph, php, S = at(y0); th = c*ph.imag; w = (np.exp(-1j*th)*S).real; ex[s] = (y0, th, w); tab.append((eps, s, 'tam', yL[4].real, yL[4].imag, th, w))
        p_(f"   tam, s = {s:4.0f}: x/|t| = {y0:+.5f};  θ = c Im φ̂ = {th:+.5f};  doğru üstünde Re Ŝ = {yL[4].real:+.3f}, Im Ŝ = {yL[4].imag:+.2f};  w = {w:+.4f};  w e^(−c Re φ̂) = {w*np.exp(-c*ph.real):+.4e}")
    if abs(eps - 3) > 0.01: continue
    F, Wf = E["flow"](sp.Float(c, 30)); Xs = sp.symbols("X"); Wx = sp.lambdify(Xs, sp.diff(sp.sympify(0) + Wf(Xs), Xs), "numpy")
    def rhs(s, y):
        X, lnA, ph, Nk, S = y; W = Wf(X)
        return [F(X), W, X*W, -(X*X/2 - 1)*W, P4*1j*(-np.exp(3*lnA - c*ph - s) - 3*np.exp(lnA - s))]
    a, ap, ph, php, S = sol(15.0); r = solve_ivp(rhs, [15.0, 3000.0], [php/(ap/a), np.log(a), ph, 10.0 + 0j, S], rtol=1e-12, atol=1e-16, method="DOP853", dense_output=True)
    def onC(s):
        X, lnA, ph, Nk, S = r.sol(s); W = Wf(X); Ws = Wx(X)*F(X); WX = W*X; WXs = Ws*X + W*F(X); pot = -np.exp(3*lnA - c*ph - s)
        la = lambda y_: lnA - 1j*y_*W - 0.5*y_*y_*(W + Ws); fi = lambda y_: ph - 1j*y_*WX - 0.5*y_*y_*(WX + WXs)
        y0 = brentq(lambda y_: (la(y_) - 0.5*c*fi(y_)).imag, -0.9, 0.9, xtol=1e-14)
        Sc = S + y0*P4*pot - 0.5j*y0*y0*P4*pot*W*(3 - c*X); th = c*fi(y0).imag
        return y0, th, (np.exp(-1j*th)*Sc).real, S, Nk.real, fi(y0).real
    y0, th, w, S, Nk, fr = onC(16.0); p_(f"   denetim s = 16: Taylor x/|t| = {y0:+.5f}, θ = {th:+.5f}, w = {w:+.4f}   (tam: {ex[16.0][0]:+.5f}, {ex[16.0][1]:+.5f}, {ex[16.0][2]:+.4f})")
    N16 = None
    for s in (16, 20, 30, 45, 60, 100, 150, 300, 600, 1000, 1500):
        y0, th, w, S, Nk, fr = onC(float(s)); tab.append((eps, s, 'akis', S.real, S.imag, th, w))
        p_(f"   s = {s:5d}: x/|t| = {y0:+.2e};  θ = {th:+.2e};  Re Ŝ = {S.real:+.3f};  Im Ŝ·sin θ katkısı = {(-S.imag*np.sin(-th)):+.3f};  w = {w:+.4f}")
import csv
with open(os.path.join(here, "gercek57_tablo.csv"), "w", newline="", encoding="utf-8") as fh:
    wr = csv.writer(fh); wr.writerow(["eps", "s", "yontem", "ReS_dogru", "ImS_dogru", "theta", "w"]); wr.writerows(tab)
open(os.path.join(here, "gercek57_cikti.txt"), "w", encoding="utf-8").write("\n".join(out) + "\n")
