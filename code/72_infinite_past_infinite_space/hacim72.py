"""Paper 72 - volumes of the two branches of Paper 48 compared with the flat bound of Paper 71.
Usage: python3 hacim72.py
"""
import numpy as np
from scipy.integrate import quad

# (a) chi_rec / R_H, R_H = c/H0. Planck 2018 VI, Table 2, TT,TE,EE+lowE+lensing.
H0, Om, th100, rstar, zstar = 67.36, 0.3153, 1.04110, 144.43, 1089.92
c = 299792.458
RH = c / H0
chi1 = rstar / (th100 / 100.0) / RH
h = H0 / 100.0
Og = 2.4728e-5 / h ** 2 * (2.7255 / 2.7255) ** 4          # photons, T = 2.7255 K
Orad = Og * (1 + 0.22711 * 3.046)                          # massless neutrinos, N_eff = 3.046
chi2 = quad(lambda z: 1 / np.sqrt(Orad * (1 + z) ** 4 + Om * (1 + z) ** 3 + 1 - Om - Orad), 0, zstar)[0]
print("(a) chi_rec / R_H: from r_*/theta_* = %.4f ; from the flat-LCDM integral (massless neutrinos) = %.4f" % (chi1, chi2))
print("    R_H = %.1f Mpc, chi_rec = %.0f Mpc" % (RH, chi1 * RH))
x = chi1

# (b) three-sphere of curvature radius R_K = R_H / sqrt|Omega_K|
print("\n(b) Three-sphere, V = 2 pi^2 R_K^3; V_ref = (4 pi/3) chi_rec^3 (Euclidean reference ball of Paper 71)")
rows = [("Paper 51: N_b > 8.5  (|Omega_K| < exp(-5.3))", np.exp(-5.3), "bound"),
        ("Paper 48: |Omega_K| < 0.002", 0.002, "bound"),
        ("Paper 51: DESI DR2 + CMB, closed prior", 1.2e-3, "bound"),
        ("Paper 51: joint fit, 95 per cent", 7.3e-4, "bound"),
        ("Paper 51: joint fit, best value (example)", 7e-6, "example")]
for name, ok, kind in rows:
    RK = 1 / np.sqrt(ok)
    u = x / RK
    eucl = 1.5 * np.pi * (RK / x) ** 3
    geod = 2 * np.pi / (2 * u - np.sin(2 * u))
    Nb = -0.5 * np.log(ok) + 5.85
    print("  %-44s |Omega_K| = %.3e  N_b = %5.2f  R_K/R_H = %7.2f  u = chi_rec/R_K = %.4f  V/V_ref = %.4e  (geodesic ball: %.4e)  [%s]"
          % (name, ok, Nb, RK, u, eucl, geod, kind))
DM = x
RKs = 1 / np.sqrt(np.exp(-5.3))
chis = RKs * np.arcsin(DM / RKs)
print("  sensitivity: if 3.1171 R_H is read as the transverse distance D_M = R_K sin(chi/R_K) on the sphere, chi_rec/R_H = %.4f and the first row becomes %.2f"
      % (chis, 1.5 * np.pi * (RKs / chis) ** 3))
flat = 1.97 ** 3 / np.sqrt(2) / (4 * np.pi / 3)
print("  ratio of the two conditional lower bounds: %.4f / %.6f = %.2f" % (1.5 * np.pi * (RKs / x) ** 3, flat, 1.5 * np.pi * (RKs / x) ** 3 / flat))
print("  flat compact space, Paper 71, D = 1.97 chi_rec: V/V_ref >= %.4f" % (1.97 ** 3 / np.sqrt(2) / (4 * np.pi / 3)))
print("  |Omega_K| at which the three-sphere would equal that flat minimum: %.4f (far outside the allowed range)"
      % ((1.5 * np.pi / (1.97 ** 3 / np.sqrt(2) / (4 * np.pi / 3))) ** (2 / 3.0) / x ** 2))

# (c) quotients S^3/Gamma: volume and action scale as 1/|Gamma|
print("\n(c) Quotients S^3/Gamma (orbifold closure assumed): V -> V/|Gamma|, I_E -> I_E/|Gamma|")
print("    ln[w(Gamma)/w(1)] = -(1 - 1/|Gamma|) * 367.1/|V_SP|  (weight of Paper 48, Eq. 5.8)")
print("    with |V_SP| = 16 |V_*| exp(-8N/3): 367.1/16 = %.5f, so ln ratio = -(1 - 1/|Gamma|) * %.5f * exp(8N/3)/|V_*|; limit |Gamma| -> infinity: exp(-367.1/|V_SP|) > 0" % (367.1 / 16, 367.1 / 16))
for g in (2, 8, 120):
    print("    |Gamma| = %3d: V/V_ref at |Omega_K| = 0.0012 -> %.1f ; ln ratio = -%.4f * 367.1/|V_SP|"
          % (g, 1.5 * np.pi * (1 / np.sqrt(1.2e-3) / x) ** 3 / g, 1 - 1.0 / g))

# (d) homogeneous shear tensors allowed by the holonomy of E1-E6
def rz(t):
    cc, s = np.cos(t), np.sin(t)
    return np.array([[cc, -s, 0], [s, cc, 0], [0, 0, 1.0]])
basis = []
for i in range(3):
    for j in range(i, 3):
        S = np.zeros((3, 3)); S[i, j] = S[j, i] = 1.0; basis.append(S)
hol = {"E1": [np.eye(3)], "E2": [rz(np.pi)], "E3": [rz(np.pi / 2)], "E4": [rz(2 * np.pi / 3)], "E5": [rz(np.pi / 3)],
       "E6": [np.diag([1.0, -1, -1]), np.diag([-1.0, 1, -1])]}
print("\n(d) Parallel symmetric trace-free tensors invariant under the holonomy (homogeneous shear modes)")
for name, gens in hol.items():
    rowsM = []
    for R in gens:
        rowsM.append(np.array([(R.T @ S @ R - S).ravel() for S in basis]).T)
    rowsM.append(np.array([[np.trace(S) for S in basis]]))
    M = np.vstack(rowsM)
    print("  %s: %d" % (name, 6 - np.linalg.matrix_rank(M, tol=1e-10)))
