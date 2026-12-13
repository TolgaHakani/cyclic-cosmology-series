# -*- coding: utf-8 -*-
"""kaynak55.py — Kenar potansiyelinin aday kaynakları: V ∝ s^{-n} t^{-m} üsleri.
11B birimleri: V_CY = s, L = t s^{-1/3};  Einstein çerçevesi: V_E = E_4/(V L)², kütle² → /(V L).  Hedef: (n, m) = (3/2, 3/2)."""
import sympy as sp, os
here = os.path.dirname(os.path.abspath(__file__)) if "__file__" in globals() else "."
s, t = sp.symbols("s t", positive=True); V = s; L = t*s**sp.Rational(-1, 3); VL = sp.simplify(V*L)
E = lambda al, be: sp.simplify(L**al*V**be/VL**2)
m32 = sp.sqrt(1/(s*t**3)); Ms2 = sp.simplify(L/VL); M11_2 = 1/VL; MCY2 = sp.simplify(V**sp.Rational(-1, 3)/VL); ML2 = sp.simplify(L**-2/VL)
C = [("akı / gravitino terimi e^K|W0|^2 = m32^2", m32**2), ("sicim ölçeği vakum enerjisi M_s^4 (tek ilmek g^4)", Ms2**2), ("aralığın 5B Casimir enerjisi (-1/L^4)", E(-4, 0)),
     ("CY ölçeği M_CY^4", MCY2**2), ("11B Casimir (-V/L^10)", E(-10, 1)), ("sınır gerilimi (V)", E(0, 1)), ("yığın G-akısı (L V^-1/3)", E(1, -sp.Rational(1, 3))),
     ("m32^4", m32**4), ("m32^2 M_s^2", m32**2*Ms2), ("m32^2 M_CY^2", m32**2*MCY2), ("m32^2 M_L^2", m32**2*ML2), ("m32^2 M_11^2", m32**2*M11_2),
     ("m32 M_s^3", m32*Ms2**sp.Rational(3, 2)), ("m32 M_11^3", m32*M11_2**sp.Rational(3, 2)), ("m32 M_CY^3", m32*MCY2**sp.Rational(3, 2)),
     ("m32 M_s^2 (M_Pl ile)", m32*Ms2), ("hedef: 11B'de -L^(1/2)", E(sp.Rational(1, 2), 0))]
out = [f"M_s^2 = {Ms2};  M_11^2 = {M11_2};  M_CY^2 = {MCY2};  M_L^2 = {ML2};  m32 = e^(K/2) = {m32}"]; rows = []
for name, e in C:
    e = sp.powsimp(sp.simplify(e), force=True); n = -sp.simplify(sp.diff(sp.log(e), s)*s); m = -sp.simplify(sp.diff(sp.log(e), t)*t)
    rows.append((float(sp.sqrt((n - sp.Rational(3, 2))**2 + (m - sp.Rational(3, 2))**2/3)), name, n, m, float(n**2 + m**2/3)))
for d, name, n, m, eps in sorted(rows): out.append(f"{name:50s} n = {str(n):5s} m = {str(m):5s} ε = {eps:6.2f}  hedefe uzaklık = {d:.2f}")
print("\n".join(out)); open(os.path.join(here, "kaynak55_cikti.txt"), "w", encoding="utf-8").write("\n".join(out) + "\n")
