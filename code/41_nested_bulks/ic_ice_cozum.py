"""Paper 41 - exact nested-warped solutions (6D and 7D).

Checks symbolically that
  6D: ds^2 = dz^2 + B^2 cosh^2(kz) [dy^2 + e^{-2cy} eta]           (c = kB)
  7D: ds^2 = du^2 + C^2 cosh^2(lu) [dz^2 + B^2 cosh^2(kz)(dy^2 + e^{-2cy} eta)]
solve the bulk Einstein equations G_AB + Lambda g_AB = 0, and returns the
relations between the constants. Both are locally AdS_D written with nested
AdS_{D-1} slices; the 4D slices are flat (Poincare).
"""
import sympy as sp


def einstein_diag(g, X):
    n = len(X)
    ginv = g.inv()
    Gam = [[[sum(ginv[i, l] * (sp.diff(g[l, j], X[k]) + sp.diff(g[l, k], X[j])
                               - sp.diff(g[j, k], X[l])) for l in range(n)) / 2
             for k in range(n)] for j in range(n)] for i in range(n)]

    def ric(j):
        return (sum(sp.diff(Gam[i][j][j], X[i]) for i in range(n))
                - sum(sp.diff(Gam[i][j][i], X[j]) for i in range(n))
                + sum(Gam[i][i][l] * Gam[l][j][j] for i in range(n) for l in range(n))
                - sum(Gam[i][j][l] * Gam[l][j][i] for i in range(n) for l in range(n)))
    R = [sp.simplify(ric(j)) for j in range(n)]
    Rs = sp.simplify(sum(ginv[i, i] * R[i] for i in range(n)))
    return [sp.simplify(R[i] - Rs * g[i, i] / 2) for i in range(n)]


def check(D):
    t, x1, x2, x3, y, z, u = sp.symbols('t x1 x2 x3 y z u')
    c, k, l, B, C, Lam = sp.symbols('c k l B C Lambda', positive=True)
    a2 = sp.exp(-2 * c * y)
    if D == 6:
        X = [t, x1, x2, x3, y, z]
        b2 = B**2 * sp.cosh(k * z)**2
        g = sp.diag(-b2 * a2, b2 * a2, b2 * a2, b2 * a2, b2, 1)
    else:
        X = [t, x1, x2, x3, y, z, u]
        b2 = B**2 * sp.cosh(k * z)**2
        c2 = C**2 * sp.cosh(l * u)**2
        g = sp.diag(-c2 * b2 * a2, c2 * b2 * a2, c2 * b2 * a2, c2 * b2 * a2, c2 * b2, c2, 1)
    G = einstein_diag(g, X)
    E = [sp.simplify((G[i] + Lam * g[i, i]) / g[i, i]) for i in range(len(X))]
    if D == 6:
        sol = {Lam: -10 * k**2, c: k * B}
    else:
        sol = {Lam: -15 * l**2, k: l * C, c: l * C * B}
    res = [sp.simplify(e.subs(sol)) for e in E]
    return sol, res


if __name__ == "__main__":
    for D in (6, 7):
        sol, res = check(D)
        print(f"D={D}: relations {sol}; residuals {set(res)}")
