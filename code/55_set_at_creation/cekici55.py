# -*- coding: utf-8 -*-
"""cekici55.py — Kenar ölçekleme çözümü çeker mi?  V = -s^{-n} t^{-m} (θ = 28,9°), iki modül (P, u); başlangıçta hız yönü δθ kadar döndürülür
ya da büyüklüğü (1+κ) ile çarpılır; CMB ölçeklerinde (duvardan 61,6 k-e-kat önce) yön, ε ve yerel eğim n_s - 1 = 2(ε - σ)/(ε - 1), σ = ∇ln s·φ̇/H."""
import numpy as np, os
from scipy.integrate import solve_ivp
here = os.path.dirname(os.path.abspath(__file__)) if "__file__" in globals() else "."
S2 = np.sqrt(2); S6 = np.sqrt(6); es = np.array([.5, np.sqrt(3)/2]); n, m = 1.5168, 1.4503; out = []
def p_(*a):
    s = " ".join(str(x) for x in a); print(s); out.append(s)
def Vbg(P, u):
    w = 2*u/S6; lcw = np.log(np.cosh(w)); th = np.tanh(w); V = -np.exp(-n*(P/S2 + 1.5*lcw) - m*(P/S2 - 0.5*lcw))
    g = -(n*np.array([1/S2, 1.5*th*2/S6]) + m*np.array([1/S2, -0.5*th*2/S6]))*V; return V, g[0], g[1]
c = np.array([(n + m)/S2, (3*n - m)/S6]); eps = .5*c @ c
p_(f"ε = {eps:.5f}, w = {2*eps/3-1:.5f};  a-e-katı başına: kayma/ρ ∝ e^(-{2*eps-6:.4f} N_a), eğrilik/ρ ∝ e^(-{2*eps-2:.3f} N_a)")
def run(dth=0.0, kap=0.0, u0=50.0):
    H0 = -np.sqrt(-Vbg(0.0, u0)[0]/(eps - 3)); v = H0*c; a = np.radians(dth); v = np.array([np.cos(a)*v[0] - np.sin(a)*v[1], np.sin(a)*v[0] + np.cos(a)*v[1]])*(1 + kap)
    def rhs(tau, y):
        P, Pd, u, ud, la = y; V, gP, gu = Vbg(P, u); H = -np.sqrt(max(.5*(Pd*Pd + ud*ud) + V, 1e-300)/3); return [z/(-H) for z in (Pd, -3*H*Pd - gP, ud, -3*H*ud - gu, H)]
    wall = lambda tau, y: y[2]; wall.terminal = True; wall.direction = -1
    s = solve_ivp(rhs, [0, 200], [0.0, v[0], u0, v[1], 0.0], events=wall, rtol=1e-11, atol=1e-13, method="DOP853", dense_output=True)
    tt = np.linspace(0, s.t[-1], 4000); P, Pd, u, ud, la = s.sol(tt); V = np.array([Vbg(p, q)[0] for p, q in zip(P, u)]); KE = .5*(Pd**2 + ud**2); H = -np.sqrt((KE + V)/3)
    e = 3*KE/(KE + V); sig = (Pd/S2 + 1.5*np.tanh(2*u/S6)*2/S6*ud)/H; Nk = la + np.log(-H)
    return Nk - Nk[-1], e, 1 + 2*(e - sig)/(e - 1), 180 - np.degrees(np.arccos((Pd*es[0] + ud*es[1])/np.sqrt(Pd**2 + ud**2))), la
Nk, e, ns, ang, la = run(); i0 = np.argmin(abs(Nk + 61.6)); i1 = np.argmin(abs(Nk + 54.6)); i2 = np.argmin(abs(Nk + 5))
p_(f"ölçekleme çözümünde: başlangıç duvardan {-Nk[0]:.1f} k-e-kat önce ({-la[-1]:.1f} a-e-kat büzülme);  n_s(61,6) = {ns[i0]:.4f}, yön açısı = {ang[i0]:.3f}°, ε = {e[i0]:.5f}")
for dth, kap in ((0.1, 0), (0.3, 0), (1.0, 0), (-1.0, 0), (0, 0.01), (0, 0.1), (0, 1.0), (0, -0.01)):
    N2, e2, ns2, a2, l2 = run(dth, kap); j0 = np.argmin(abs(N2 + 61.6)); j1 = np.argmin(abs(N2 + 54.6)); j2 = np.argmin(abs(N2 + 5))
    p_(f" δθ = {dth:+.1f}°, δ|v|/|v| = {kap:+.2f}: açı sapması başta {a2[0]-ang[0]:+.3f}° → CMB'de {a2[j0]-ang[i0]:+.3f}° → duvara 5 k-e-kat kala {a2[j2]-ang[i2]:+.3f}°;  ε−3: {e2[0]-3:.5f} → {e2[j0]-3:.5f};  n_s = {ns2[j0]:.4f} (Δ = {ns2[j0]-ns[i0]:+.4f}), koşu ≈ {(ns2[j1]-ns2[j0])/7:+.5f}")
k = 2*np.sqrt(3)*np.sin(np.radians(28.9))*np.pi/180; p_(f"duyarlılık: dn_s/dθ = {k:.4f} / derece  →  σ(n_s) = 0,003–0,004 için δθ ≈ {0.003/k:.2f}–{0.004/k:.2f}°")
open(os.path.join(here, "cekici55_cikti.txt"), "w", encoding="utf-8").write("\n".join(out) + "\n")
