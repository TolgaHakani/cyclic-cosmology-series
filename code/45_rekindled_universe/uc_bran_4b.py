# -*- coding: utf-8 -*-
"""Makale 45 / Paper 45 — Üç branın 4B etkin kuramı ve yutma anı / 4D effective theory of
three branes and the absorption event.

Eylem (M^3/k birimi): L = sum_i s_i [a_i^2 R + 6 (d a_i)^2], s_i = gerilim/sigma_c, orbifold
aralığında sayıldığında (-1, +2, -1). a_b = 1 ayarında u = a_v, h = a_h.
Kontrol: iki branlı RS1 için Brans-Dicke omega = 3 Psi / (2(1-Psi)) (Garriga-Tanaka 2000).
Yutma (u -> 1): dürtü yalnız u yönünde; p_h korunur.
Çıktı / output: uc_bran_4b_cikti.txt
"""
import sympy as sp

u, h, ud, hd, k, yb, Ld, r, w, Psi = sp.symbols('u h udot hdot k ybdot Ldot r w Psi', real=True)
out = []
p = out.append

F = 2 - u**2 - h**2
dF = [sp.diff(F, u), sp.diff(F, h)]
G = sp.Matrix(2, 2, lambda i, j: (6/F if i == j else 0) + sp.Rational(3, 2)*dF[i]*dF[j]/F**2)
p("Einstein çerçevesi moduli metriği G_ij / moduli metric:")
p(str(sp.simplify(G)))
p("det G = " + str(sp.factor(sp.simplify(G.det()))) + "  (> 0 for F > 0: hayalet yok / no ghost)")

Fr = 1 - h**2
om = sp.simplify((6/(sp.diff(Fr, h)**2)*Fr).subs(h, sp.sqrt(1 - Psi)))
p("RS1 omega(Psi) = " + str(sp.simplify(om)) + "   (Garriga-Tanaka: 3 Psi/(2(1-Psi)))")

sub = {ud: -k*yb, hd: -k*h*(Ld - yb)}
G1 = G.subs(u, 1)
v = sp.Matrix([ud, hd]).subs(sub)
E0 = sp.simplify((v.T*G1*v)[0]/2)
ph = sp.simplify(G1[1, 0]*v[0] + G1[1, 1]*v[1])
E1 = sp.simplify(ph**2/(2*G1[1, 1]))
fr = sp.factor(sp.simplify((E1/E0).subs({Ld: r*yb, h: w})))
p("p_h (u=1) = " + str(ph))
p("Einstein-çerçevesi radyon kinetik kesri f_r(r = Ldot/ybdot, w) = " + str(fr))
p("r = sqrt(2) (5B: gizli bran durgun, mu_B = 0) -> f_r = " + str(sp.simplify(fr.subs(r, sp.sqrt(2)))))
p("Not: bu kesir Hubble kipidir (w ~ 1/a); Jordan çerçevesinde enerji taşımaz, kararsız")
p("radyonda a^-6 ile seyrelir. Kararlı radyonda salınıma dönüşür (kararli_tekme.py).")

open("uc_bran_4b_cikti.txt", "w").write("\n".join(out) + "\n")
print("\n".join(out))
