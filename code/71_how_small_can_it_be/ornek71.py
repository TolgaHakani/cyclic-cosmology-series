"""Paper 71 - auxiliary numbers: angle test, curvature examples, conditional volume numbers.
Usage: python3 ornek71.py
"""
import numpy as np
from scipy.integrate import quad

print("(a) Angle test: region 0 < y < x/(1+x^2)^p, 0 < x < R, unit thickness")
for p, exact in ((1.0, lambda R: 0.5 * np.log(1 + R * R)), (1.5, lambda R: 1 - 1 / np.sqrt(1 + R * R))):
    for R in (10.0, 1000.0):
        num = quad(lambda x: x / (1 + x * x) ** p, 0, R, limit=400)[0]
        print("  p = %.1f  R = %6.0f  numerical %.9f  closed form %.9f" % (p, R, num, exact(R)))
    print("  p = %.1f: opening angle at the origin = 45 deg in both cases; limit R -> infinity: %s"
          % (p, "diverges" if p == 1.0 else "1"))

print("\n(b) Hyperbolic cusp dl^2 = dr^2 + exp(-2r)(dx^2+dy^2), 0<x<Lx, 0<y<Ly, r>0: volume / (Lx Ly)")
print("  numerical %.9f  closed form 0.5" % quad(lambda r: np.exp(-2 * r), 0, np.inf)[0])

print("\n(c) Three-sphere: total volume 2 pi^2 R_K^3 over the volume of a geodesic ball of radius chi = u R_K")
for u in (0.2, 0.22, 0.24):
    print("  u = %.2f  ratio = 2 pi/(2u - sin 2u) = %.1f" % (u, 2 * np.pi / (2 * u - np.sin(2 * u))))

print("\n(d) Conditional volume numbers; V_ref = (4 pi/3) chi_rec^3")
vref = 4 * np.pi / 3
for lab, D in (("D = 1.94 chi_rec (cubic-torus limit R_i > 0.97 chi_rec)", 1.94),
               ("D = 1.97 chi_rec (98.5 per cent of the LSS diameter)", 1.97),
               ("D = 2.00 chi_rec (LSS diameter)", 2.0)):
    print("  %-58s V_min/chi^3 = %.4f  V_min/V_ref = %.4f  cubic torus L=D: %.4f  every observer E6 (2 D^3): %.4f"
          % (lab, D ** 3 / np.sqrt(2), D ** 3 / np.sqrt(2) / vref, D ** 3 / vref, 2 * D ** 3 / vref))
print("  ratio cubic torus / minimum = sqrt(2) = %.6f" % np.sqrt(2))

print("\n(e) Reference ball and distinct physical points, D = 1.97 chi_rec, twelve nearest images at D")
D = 1.97
h = 1 - D / 2
cap = np.pi * h * h * (3 - h) / 3            # one spherical cap beyond the bisecting plane, chi_rec = 1
print("  cap height h = %.4f chi_rec; second image shell at sqrt(2) D = %.4f chi_rec > 2 chi_rec: caps of height h do not overlap" % (h, np.sqrt(2) * D))
print("  volume lost in 12 caps / V_ref = %.9f" % (12 * cap / vref))
print("  V_min / V_distinct = %.6f   (V_min / V_ref = %.6f)" % (D ** 3 / np.sqrt(2) / (vref - 12 * cap), D ** 3 / np.sqrt(2) / vref))
print("  ideal matched-circle angular radius arccos(D / 2 chi_rec) = %.4f deg" % np.degrees(np.arccos(D / 2)))
