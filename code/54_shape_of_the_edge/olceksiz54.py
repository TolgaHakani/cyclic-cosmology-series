# -*- coding: utf-8 -*-
"""olceksiz54.py — Özdeşlik: K = -ln(S+S̄) - 3 ln(T+T̄), W = c S^a T^b için
V = e^K (K^{ij̄} D_iW D̄_jW̄ - 3|W|²) = (ε - 3) e^K |W|²,  e^K|W|² ∝ s^{-n} t^{-m}, n = 1 - 2a, m = 3 - 2b, ε = n² + m²/3  (gerçek eksende).
Ayrıca iki tek terimli W = c1 S^{a1}T^{b1} + c2 S^{a2}T^{b2} için çapraz terimin katsayısı G12 = n1 n2 + m1 m2/3 - 3."""
import sympy as sp
out = []
def p_(*a):
    s = " ".join(str(x) for x in a); print(s); out.append(s)
S, Sb, T, Tb = sp.symbols('S Sb T Tb'); a, b, a2, b2, c1, c2 = sp.symbols('a b a2 b2 c1 c2', real=True); s, t = sp.symbols('s t', positive=True)
K = -sp.log(S + Sb) - 3*sp.log(T + Tb)
def V_of(W, Wb):
    KSS = sp.diff(K, S, Sb); KTT = sp.diff(K, T, Tb)
    DS = sp.diff(W, S) + sp.diff(K, S)*W; DT = sp.diff(W, T) + sp.diff(K, T)*W
    DSb = sp.diff(Wb, Sb) + sp.diff(K, Sb)*Wb; DTb = sp.diff(Wb, Tb) + sp.diff(K, Tb)*Wb
    return sp.exp(K)*(DS*DSb/KSS + DT*DTb/KTT - 3*W*Wb)
real = {S: s, Sb: s, T: t, Tb: t}
W = S**a*T**b; Wb = Sb**a*Tb**b
V = sp.simplify(V_of(W, Wb).subs(real)); eKW = sp.simplify((sp.exp(K)*W*Wb).subs(real))
n, m = 1 - 2*a, 3 - 2*b
p_("V / (e^K |W|²) =", sp.factor(sp.simplify(V/eKW))); p_("ε - 3 =", sp.expand(n**2 + m**2/3 - 3)); p_("fark =", sp.simplify(V/eKW - (n**2 + m**2/3 - 3)))
p_("W sabit (a = b = 0): V/(e^K|W|²) =", sp.simplify((V/eKW).subs({a: 0, b: 0})), " (n, m) = (1, 3), ε = 4")
W2 = c1*S**a*T**b + c2*S**a2*T**b2; W2b = c1*Sb**a*Tb**b + c2*Sb**a2*Tb**b2
V2 = sp.expand(sp.simplify(V_of(W2, W2b).subs(real)*16*s*t**3)); cross = sp.simplify(V2.coeff(c1, 1).coeff(c2, 1)/(2*s**(a + a2)*t**(b + b2)))
n2, m2 = 1 - 2*a2, 3 - 2*b2
p_("çapraz terim katsayısı G12 =", sp.factor(cross)); p_("n1 n2 + m1 m2/3 - 3 farkı =", sp.simplify(cross - (n*n2 + m*m2/3 - 3)))
p_("Kenarın sınır noktası (n, m) = (3/2, 3/2): a = -1/4, b = 3/4, ε - 3 =", (n**2 + m**2/3 - 3).subs({a: -sp.Rational(1, 4), b: sp.Rational(3, 4)}))
open("olceksiz54_cikti.txt", "w", encoding="utf-8").write("\n".join(out) + "\n")
