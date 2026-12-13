# -*- coding: utf-8 -*-
"""eylem57.py — Kapalı yaratılış eyerinin Öklid eyleminin gerçek kısmı, ε ≈ 3 (ekpirotik dal).
S_E = 4π² ∫ dτ (a³ V − 3a)  (8πG = 1; de Sitter denetimi: −12π²/V).  V = −e^{−cφ}, c = √(2ε), kutupta |V_SP| = 1.
Yol: τ = 0 → −i → Re τ_c − i → τ_c − 0,05 i → τ_c + i t, t = −e^{−s}.  Gerçek kaydırma φ → φ + Δ eylemi e^{cΔ} ile çarpar."""
import numpy as np, os, sys
from scipy.integrate import solve_ivp
here = os.path.dirname(os.path.abspath(__file__)) if "__file__" in globals() else "."
P4 = 4*np.pi**2
def make(c):
    def f(y):
        a, ap, ph, php, S = y; V = -np.exp(-c*ph)
        return np.array([ap, -(a/3)*(php*php + V), php, -3*ap/a*php - c*V, P4*(a**3*V - 3*a)])
    return f
def seg(f, y, t0, t1):
    d = t1 - t0; return solve_ivp(lambda l, yy: d*f(yy), [0, 1], y, rtol=1e-12, atol=1e-14, method="DOP853").y[:, -1]
def saddle(eps, guess, smax=16.2):
    c = np.sqrt(2*eps); phi0 = -1j*np.pi*eps/(eps - 1)/c; V = -np.exp(-c*phi0); Vp = -c*V; tau = -1e-3j; f = make(c)
    y0 = np.array([tau - V*tau**3/18, 1 - V*tau**2/6, phi0 + Vp*tau**2/8, Vp*tau/4, P4*(-1.5*tau**2)], dtype=complex)
    yA = seg(f, y0, tau, -1j); tc = complex(guess)
    for d in [0.1, 0.03, 0.01, 3e-3, 1e-3, 1e-4, 1e-5, 1e-6, 1e-7, 1e-8, 1e-9, 1e-10]:
        yB = seg(f, yA, -1j, tc.real - 1j); tp = tc - 1j*d; yC = seg(f, yB, tc.real - 1j, tp); tc = tp - 1.0/((c/2)*yC[3])
    yB = seg(f, yA, -1j, tc.real - 1j); yC = seg(f, yB, tc.real - 1j, tc - 0.05j)
    sol = solve_ivp(lambda s, yy: 1j*np.exp(-s)*f(yy), [-np.log(0.05), smax], yC, rtol=1e-12, atol=1e-20, method="DOP853", dense_output=True)
    return c, tc, V, sol.sol
if __name__ == "__main__":
    out = []
    def p_(*a):
        s = " ".join(str(x) for x in a); print(s, flush=True); out.append(s)
    g = 0.9824 - 0.9810j
    for eps in (3.00108, 3.00181, 3.0, 2.99, 2.95, 2.9, 3.01, 3.05, 3.1, 3.2):
        try:
            c, tc, V, sol = saddle(eps, g)
        except Exception as e:
            p_(f"ε = {eps}: {type(e).__name__}"); continue
        p_(f"== ε = {eps}: τ_c = {tc:.6f};  V_SP = {V:.5f};  −cos(πε/(ε−1)) = {-np.cos(np.pi*eps/(eps-1)):+.5f}")
        for s in (4, 6, 8, 10, 12, 14, 16):
            a, ap, ph, php, S = sol(s); t = -np.exp(-s); Vs = -np.exp(-c*ph); pot = a**3*Vs*(-t)
            p_(f"   s = {s:2d}: Re S_E = {S.real:+.5f}  Im S_E = {S.imag:+.3f};  Im a/Re a = {a.imag/a.real:+.2e};  a³V(−t) = {pot.real:+.4f} {pot.imag:+.2e}i;  Im φ = {ph.imag:+.2e}")
    open(os.path.join(here, "eylem57_cikti.txt"), "w", encoding="utf-8").write("\n".join(out) + "\n")
