# -*- coding: utf-8 -*-
"""
egim48.py — Makale 48 hazırlığı: "sabit kırmızı sapma" kapısının sınanması (acik48 A2-iv'te 'türetilmedi' diye not edilen).

Soru: Scherk–Schwarz yarıçapı R bir potansiyelle tutuluyorsa, tek döngü Casimir terimi −A s^{-2} R^{-4} ölçek değişmez
(n = 2, n_s = 1) kalır mı, yoksa R*(s) ∝ s^δ ile n = 2 + 4δ mi olur?  Model:
     V(s, R) = −A s^{-2} R^{-4} + B s^{-n_U} R^{-q}      (ikinci terim R'yi tutan itici duvar; n_U: dilaton üssü = döngü + 1)
(1) R yönünde en küçük değer ve vadideki etkin üs (sympy);  (2) gözlenen n_s için gereken (n_U, q);
(3) vadinin sertliği m_R/|H| ve eğimle bağı;  (4) iki alanlı dinamik denetim (ε ölçümü).
"""
import numpy as np, sympy as sp
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
out = []
def p_(*a):
    s = " ".join(str(x) for x in a); print(s); out.append(s)

s, R, A, B, q, nU = sp.symbols("s R A B q n_U", positive=True)
V = -A*s**-2*R**-4 + B*s**-nU*R**-q
Rst = sp.solve(sp.Eq(sp.diff(V, R), 0), R)
Rq = (q*B*s**(2 - nU)/(4*A))**(1/(q - 4))
p_("(1) Vadi: ∂V/∂R = 0 →  R*^(q−4) = q B s^(2−n_U) / (4A)")
vals = {A: 1.3, B: 0.7, q: 37.0, nU: 3.0}
def num(expr, sv): return float(expr.subs(vals).subs(s, sv))
p_(f"    sayısal denetim (A = 1,3; B = 0,7; q = 37; n_U = 3): ∂V/∂R|_R* = {num(sp.diff(V, R).subs(R, Rq), 5.0):.1e} (s = 5), {num(sp.diff(V, R).subs(R, Rq), 50.0):.1e} (s = 50)")
Vmin = V.subs(R, Rq)
neff = -s*sp.diff(Vmin, s)/Vmin
p_(f"    vadide V ∝ −s^(−n_etkin): n_etkin = {num(neff, 5.0):.8f} (s = 5), {num(neff, 50.0):.8f} (s = 50);  2 + 4(2 − n_U)/(q − 4) = {2 + 4*(2 - 3.0)/(37.0 - 4):.8f}")
p_("    yani n_etkin = 2 + 4δ,  δ = d ln R*/d ln s = (2 − n_U)/(q − 4); itici terimin Casimir terimine oranı vadide r = 4/q (sabit) → kayma yok")
VRR = (R**2*sp.diff(V, R, 2)).subs(R, Rq)/(A*s**-2*Rq**-4)
p_(f"    R² V_RR / |V_Casimir| = {num(VRR, 5.0):.6f};  4(q − 4) = {4*(37.0 - 4):.6f}")

b = 2*np.sqrt(2.0)
def ns_of_n(n):
    c = n*np.sqrt(2.0); return 1 + 2*c*(c - b)/(c*c - 2)
p_("\n(2) Tayf: n_s − 1 = 2c(c − b)/(c² − 2), c = √2 n_etkin, b = 2√2")
for nsv in [0.9650, 0.9682, 0.9714]:
    n = brentq(lambda x: ns_of_n(x) - nsv, 1.5, 2.0)
    dl = (n - 2)/4
    p_(f"    n_s = {nsv}: n_etkin = {n:.5f}, δ = {dl:+.5f};  gereken diklik q = 4 + (n_U − 2)/|δ|:  n_U = 3 → q = {4 + 1/abs(dl):.0f};  n_U = 4 → q = {4 + 2/abs(dl):.0f}")
p_("    n_U ≤ 2 (ağaç ya da aynı döngü düzeyinde duvar): δ ≥ 0 → n_s ≥ 1.  Kırmızı eğim yalnız DAHA YÜKSEK döngü düzeyinde,")
p_("    çok dik (q ~ 10²) bir duvarla çıkar.")

p_("\n(3) Vadinin sertliği: kinetik terim ½κ²(∂ ln R)² ise m_R² = R²V_RR/κ² = 4(q − 4)|V_Cas|/κ²; H² ≈ |V|/(ε − 3)")
for (nu, qq) in [(3, 20), (3, 40), (3, 100), (3, 175), (3, 400), (4, 346)]:
    dl = (2 - nu)/(qq - 4); n = 2 + 4*dl; eps = n*n; Vtot = 1 - 4/qq
    mR2_over_H2 = 4*(qq - 4)*(eps - 3)/Vtot                      # κ = 1
    p_(f"    n_U = {nu}, q = {qq:3d}: δ = {dl:+.5f}, n_s = {ns_of_n(n):.4f}, ε = {eps:.3f}, m_R/|H| = {np.sqrt(mR2_over_H2):6.1f}/κ")
p_("    q ≫ 4 için:  1 − n_s ≈ (16/3)(n_U − 2)/(q − 4)  ve  (m_R/H)² ≈ 4q/κ²  ⇒  1 − n_s ≈ (64/3)(n_U − 2)/(κ m_R/H)²")
mr = np.sqrt((64/3)/0.0318)
p_(f"    gözlenen 1 − n_s = 0,0318 ve n_U = 3 için: κ·m_R/|H| ≈ {mr:.1f} (1σ: {np.sqrt((64/3)/0.0350):.1f}–{np.sqrt((64/3)/0.0286):.1f})")

p_("\n(4) Dinamik denetim: (φ, ρ) = (ln s/√2, κ ln R), κ = 1; vadiden başlat, ε'yi ölç")
def run(nu, qq, kap=1.0, eta=0.0):
    Bc = 1.0; Ac = 1.0
    def lnV_parts(ph, rh):
        v1 = -Ac*np.exp(-2*np.sqrt(2)*ph - 4*rh/kap); v2 = Bc*np.exp(-nu*np.sqrt(2)*ph - qq*rh/kap)
        Vt = v1 + v2
        c1 = (2*np.sqrt(2)*v1 + nu*np.sqrt(2)*v2)/Vt; c2 = (4/kap*v1 + qq/kap*v2)/Vt     # c_i = −∂ ln|V|/∂Φ_i
        return Vt, c1, c2
    def rhs(n, y):
        X1, X2, ph, rh = y
        Vt, c1, c2 = lnV_parts(ph, rh)
        eps = 3*(X1*X1 + X2*X2); Y2 = X1*X1 + X2*X2 - 1.0
        return [-X1*(eps - 3) + np.sqrt(1.5)*c1*Y2, -X2*(eps - 3) + np.sqrt(1.5)*c2*Y2, -np.sqrt(6)*X1, -np.sqrt(6)*X2]
    ph0 = 6.0
    rh0 = kap*np.log(qq*Bc*np.exp((2 - nu)*np.sqrt(2)*ph0)/(4*Ac))/(qq - 4) + eta
    dl = (2 - nu)/(qq - 4); n = 2 + 4*dl; cc = n*np.sqrt(2)
    X1 = cc/np.sqrt(6); X2 = X1*kap*dl*np.sqrt(2)                 # dρ/dφ = κ δ √2
    sol = solve_ivp(rhs, [0, 2.2], [X1, X2, ph0, rh0], rtol=1e-11, atol=1e-13, method="DOP853", dense_output=True)
    ns_ = np.linspace(0.6, 2.2, 400); Y = sol.sol(ns_)
    eps = 3*(Y[0]**2 + Y[1]**2)
    return n*n, eps.mean(), eps.std(), np.ptp(Y[2])
for (nu, qq) in [(3, 175), (3, 40), (4, 346)]:
    e_th, e_m, e_s, dphi = run(nu, qq)
    p_(f"    n_U = {nu}, q = {qq}: beklenen ε = n_etkin² = {e_th:.5f}; ölçülen ⟨ε⟩ = {e_m:.5f} ± {e_s:.1e} (Δφ = {dphi:.2f} M_Pl boyunca)")
e_th, e_m, e_s, dphi = run(3, 175, eta=0.002)
p_(f"    n_U = 3, q = 175, vadiden %0,2 sapmış başlangıç: ⟨ε⟩ = {e_m:.5f} ± {e_s:.1e} (büzülmede R salınımı sönmez → vadide başlamak bir koşuldur)")
open("./egim48_cikti.txt", "w", encoding="utf-8").write("\n".join(out) + "\n")
