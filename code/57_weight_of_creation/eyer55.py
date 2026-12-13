# -*- coding: utf-8 -*-
"""eyer55.py — Yaratılış eyeri ε → 3 yakınında ölçekleme çözümüne nasıl yaklaşır?
Kapalı sınırsızlık eyeri (Battarra–Lehners kurulumu; Makale 48/50): V = -e^{-cφ}, kutupta c φ_I = -π ε/(ε-1) (Makale 50), τ = τ_c + i t.
Eğrilik önemsizleşince (s = -ln(-t) ≳ 9) denklemler tek değişkenli akışa iner:  X = φ̇/H,  w = H(-t) = W(X),
   dX/ds = W(X) (X²/2 - 3)(X - c),   W = -[1 + (X²/2 - 3)(X - c) W'(X)]/(X²/2)   (yinelemeyle; ölçekleme çözümünde W = -1/ε),
   dN_k/ds = -(X²/2 - 1) W.   Eksenin yerel eğimi: n_s - 1 = 2(X²/2 - 2nX/c)/(X²/2 - 1)."""
import numpy as np, sympy as sp, os
from scipy.integrate import solve_ivp
here = os.path.dirname(os.path.abspath(__file__)) if "__file__" in globals() else "."
def _make(c):
    def f(y):
        a, ap, ph, php = y; V = -np.exp(-c*ph)
        return np.array([ap, -(a/3)*(php*php + V), php, -3*ap/a*php - c*V])
    return f
def _seg(f, y, t0, t1):
    d = t1 - t0; return solve_ivp(lambda l, yy: d*f(yy), [0, 1], y, rtol=1e-12, atol=1e-14, method="DOP853").y[:, -1]
def saddle(eps, guess=0.9824-0.9810j):
    """Tam eyer: τ_c ve Lorentz doğrusu boyunca çözüm (s = -ln(-t) ∈ [3, 16])."""
    c = np.sqrt(2*eps); phi0 = -1j*np.pi*eps/(eps - 1)/c; V = -np.exp(-c*phi0); Vp = -c*V; tau = -1e-3j; f = _make(c)
    y0 = np.array([tau - V*tau**3/18, 1 - V*tau**2/6, phi0 + Vp*tau**2/8, Vp*tau/4], dtype=complex)
    yA = _seg(f, y0, tau, -1j); tc = complex(guess)
    for d in [0.1, 0.03, 0.01, 3e-3, 1e-3, 1e-4, 1e-5, 1e-6, 1e-7, 1e-8, 1e-9, 1e-10]:
        yB = _seg(f, yA, -1j, tc.real - 1j); tp = tc - 1j*d; yC = _seg(f, yB, tc.real - 1j, tp); tc = tp - 1.0/((c/2)*yC[3])
    yB = _seg(f, yA, -1j, tc.real - 1j); yC = _seg(f, yB, tc.real - 1j, tc - 0.05j)
    sol = solve_ivp(lambda s, yy: 1j*np.exp(-s)*f(yy), [-np.log(0.05), 16.2], yC, rtol=1e-12, atol=1e-20, method="DOP853", dense_output=True)
    def XW(s):
        a, ap, ph, php = sol.sol(s); return php/(ap/a), 1j*(ap/a)*np.exp(-s), 1/ap**2
    return c, tc, XW
_X = sp.symbols("X")
def flow(c):
    el = _X**2/2; W = -2/_X**2
    for _ in range(6): W = -(1 + (el - 3)*(_X - c)*sp.diff(W, _X))/el
    return sp.lambdify(_X, W*(el - 3)*(_X - c), "numpy"), sp.lambdify(_X, W, "numpy")
def history(eps, smax=3000.0, s1=9.0, guess=0.9824-0.9810j):
    """X(s) ve N_k(s) (yaratılıştan itibaren; s = 0'da N_k = 0 alınır, s < s1 için N_k = 2s/3)."""
    c, tc, XW = saddle(eps, guess); F, Wf = flow(sp.Float(c, 30)); X1 = XW(s1)[0]
    r = solve_ivp(lambda s, y: [F(y[0]), -(y[0]**2/2 - 1)*Wf(y[0])], [s1, smax], [X1, 2*s1/3 + 0j], rtol=1e-11, atol=1e-14, method="DOP853", dense_output=True)
    return c, tc, XW, r.sol
if __name__ == "__main__":
    out = []
    def p_(*a):
        s = " ".join(str(x) for x in a); print(s, flush=True); out.append(s)
    for eps, n in ((3.00181, 1.5168), (3.00108, 1.51645), (3.00078, 1.5140)):
        c, tc, XW, sol = history(eps); ns = lambda X: 1 + 2*(X*X/2 - 2*n*X/c)/(X*X/2 - 1)
        p_(f"== ε = {eps} (c = {c:.6f}, √6 = {np.sqrt(6):.6f}); τ_c = {tc:.6f}; çekicide n_s = {ns(c):.4f}")
        for s in (6.0, 9.0, 12.0, 15.0):
            X, w, Ok = XW(s); p_(f"  tam eyer, s = {s:.0f}: X - c = {X.real-c:+.5f} {X.imag:+.5f}i;  w = {w.real:+.5f} {w.imag:+.5f}i;  eğrilik payı {abs(Ok):.1e}")
        Xp = sol(15.0)[0]; Xe = XW(15.0)[0]; p_(f"  denetim (s = 9 → 15): indirgenmiş akış X - c = {Xp.real-c:+.6f} {Xp.imag:+.6f}i;  tam eyer {Xe.real-c:+.6f} {Xe.imag:+.6f}i")
        for s in (15, 30, 60, 100, 150, 300, 600, 1000, 1500, 3000):
            X, Nk = sol(s); al = ((ns(sol(s + 1)[0]) - ns(sol(s - 1)[0]))/(sol(s + 1)[1] - sol(s - 1)[1])).real
            p_(f"   N_k = {Nk.real:7.1f}: X - c = {X.real-c:+.5f} {X.imag:+.1e}i;  ε_etkin - 3 = {(X*X/2).real-3:.5f};  n_s = {ns(X).real:.4f} (Δ = {ns(X).real-ns(c):+.4f}; Δ·N_k = {(ns(X).real-ns(c))*Nk.real:.2f});  koşu = {al:+.1e};  Im X/Re X = {X.imag/X.real:+.1e}")
    import csv
    c, tc, XW, sol = history(3.00108); n = 1.51645; ns = lambda X: 1 + 2*(X*X/2 - 2*n*X/c)/(X*X/2 - 1)
    with open(os.path.join(here, "eyer55_tablo.csv"), "w", newline="", encoding="utf-8") as fh:
        wr = csv.writer(fh); wr.writerow(["s", "Nk", "ReX_minus_c", "ImX", "ns", "dns"])
        for s in np.geomspace(12, 3000, 240):
            X, Nk = sol(s); wr.writerow([f"{s:.4f}", f"{Nk.real:.4f}", f"{X.real-c:.8f}", f"{X.imag:.4e}", f"{ns(X).real:.6f}", f"{ns(X).real-ns(c):.6f}"])
    open(os.path.join(here, "eyer55_cikti.txt"), "w", encoding="utf-8").write("\n".join(out) + "\n")
