"""Paper 41 - independent checks.

(1) The 6D nested metric is maximally symmetric (locally AdS6):
    R_ABCD = -k^2 (g_AC g_BD - g_AD g_BC).
(2) The lightest inter-pair mode by a second method: finite differences on
    the Schroedinger form in the conformal-like variable, compared with the
    two-well formula mu1 = 9.03 sqrt(1+omega^-3) e^{-2.5 d1}.
"""
import numpy as np
import sympy as sp
from scipy.linalg import eigh_tridiagonal


def riemann_check():
    t, x1, x2, x3, y, z = X = sp.symbols('t x1 x2 x3 y z')
    k, B = sp.symbols('k B', positive=True)
    c = k * B
    b2 = B**2 * sp.cosh(k * z)**2
    a2 = sp.exp(-2 * c * y)
    g = sp.diag(-b2 * a2, b2 * a2, b2 * a2, b2 * a2, b2, 1)
    n = 6; gi = g.inv()
    Gam = [[[sp.simplify(sum(gi[i, l] * (sp.diff(g[l, j], X[kk]) + sp.diff(g[l, kk], X[j])
             - sp.diff(g[j, kk], X[l])) for l in range(n)) / 2) for kk in range(n)]
            for j in range(n)] for i in range(n)]
    bad = 0
    for (A, Bb) in [(0, 4), (0, 5), (4, 5), (1, 2), (1, 5), (2, 4)]:
        # R^A_{B A B} (no sum)
        Rup = (sp.diff(Gam[A][Bb][Bb], X[A]) - sp.diff(Gam[A][Bb][A], X[Bb])
               + sum(Gam[A][A][l] * Gam[l][Bb][Bb] - Gam[A][Bb][l] * Gam[l][Bb][A] for l in range(n)))
        R = sp.simplify(g[A, A] * Rup)
        target = sp.simplify(-k**2 * (g[A, A] * g[Bb, Bb]))
        if sp.simplify(R - target) != 0:
            bad += 1
    return bad


def two_well(d1, d2):
    om = np.cosh(d2) / np.cosh(d1)
    return np.sqrt(256 / np.pi * (1 + om**-3)) * np.exp(-2.5 * d1), om


def fd_mode(d1, d2, N=40000):
    # Liouville transform: psi = b^{-3/2} u, measure dz; operator
    # -(1/b^3)(b^5 psi')' = mu^2 psi  ->  symmetric tridiagonal in u with weight.
    z = np.linspace(-d1, d2, N); h = z[1] - z[0]
    B = 1 / np.cosh(d1); b = B * np.cosh(z)
    p = b**5; w = b**3
    pm = 0.5 * (p[:-1] + p[1:])
    diag = np.zeros(N); off = np.zeros(N - 1)
    diag[:-1] += pm / h**2; diag[1:] += pm / h**2; off[:] = -pm / h**2
    s = 1 / np.sqrt(w)                       # symmetric scaling D^{-1/2} K D^{-1/2}
    d = diag * s * s; o = off * s[:-1] * s[1:]
    vals = eigh_tridiagonal(d, o, select='i', select_range=(0, 2), eigvals_only=True)
    return np.sqrt(np.abs(vals[1]))


if __name__ == "__main__":
    print("Riemann maximal-symmetry mismatches:", riemann_check())
    for d1, d2 in [(4, 4), (6, 3), (8, 5), (5, 8), (10, 7)]:
        est, om = two_well(d1, d2)
        print(f"d1={d1} d2={d2} omega={om:.3e}: FD mu1={fd_mode(d1,d2):.4e}  two-well={est:.4e}")
