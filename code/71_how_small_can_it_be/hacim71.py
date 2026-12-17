"""Paper 71 - volume of compact flat three-manifolds under an image-distance threshold.

For each orientable compact Euclidean topology E1-E6 the script
  (1) evaluates explicit constructions that reach V = D^3/sqrt(2),
  (2) searches numerically for smaller V/D^3 (differential evolution + Nelder-Mead),
  (3) computes the smallest volume when EVERY observer must satisfy the threshold.
D is the distance from the observer to its nearest distinct image in the covering space.
Usage: python3 hacim71.py [number_of_seeds]
"""
import sys
import itertools
import numpy as np
from scipy.optimize import differential_evolution, minimize

I3 = np.eye(3)
NR = np.array(list(itertools.product(range(-3, 4), repeat=3)), float)
BOUND = 1.0 / np.sqrt(2.0)


def rz(t):
    c, s = np.cos(t), np.sin(t)
    return np.array([[c, -s, 0.0], [s, c, 0.0], [0.0, 0.0, 1.0]])


def reduce_basis(B):
    """Pairwise (Lagrange-type) reduction of the lattice basis in the columns of B."""
    B = B.copy()
    for _ in range(200):
        changed = False
        order = np.argsort(np.linalg.norm(B, axis=0))
        B = B[:, order]
        for i in range(3):
            for j in range(3):
                if i == j:
                    continue
                k = np.round(B[:, i] @ B[:, j] / (B[:, j] @ B[:, j]))
                if k != 0:
                    B[:, i] = B[:, i] - k * B[:, j]
                    changed = True
        if not changed:
            break
    return B


def powers(A, b, m):
    """Coset representatives g^0 .. g^(m-1) of the screw motion x -> A x + b."""
    out, Ak, bk = [], I3.copy(), np.zeros(3)
    for _ in range(m):
        out.append((Ak.copy(), bk.copy()))
        Ak, bk = A @ Ak, A @ bk + b
    return out


def dmin(x, B, cosets, count=False):
    """Distance from x to its nearest distinct image. All cosets are included; lattice
    translations are enumerated in a finite neighbourhood (coefficients -3..3) of the reduced basis."""
    Br = reduce_basis(B)
    L = NR @ Br.T
    Bi = np.linalg.inv(Br)
    alld = []
    for i, (A, b) in enumerate(cosets):
        v0 = (A - I3) @ x + b
        v0 = v0 - Br @ np.round(Bi @ v0)
        d = np.linalg.norm(v0 + L, axis=1)
        if i == 0:
            d = d[d > 1e-12]
        alld.append(d)
    alld = np.concatenate(alld)
    dm = alld.min()
    if count:
        return dm, int(np.sum(alld < dm * (1 + 1e-6)))
    return dm


def dall(B, cosets):
    """Smallest displacement over all points: the bound valid for every observer."""
    Br = reduce_basis(B)
    L = NR @ Br.T
    best = np.inf
    for i, (A, b) in enumerate(cosets):
        if i == 0:
            d = np.linalg.norm(L, axis=1)
            d = d[d > 1e-12]
        else:
            w, V = np.linalg.eig(A)
            u = np.real(V[:, np.argmin(np.abs(w - 1.0))])
            u = u / np.linalg.norm(u)
            d = np.abs((b + L) @ u)          # translation part along the screw axis
        best = min(best, d.min())
    return best


# ---- topologies: params -> (B, cosets, V, x) ---------------------------------
def e1(p):
    B = np.array([[p[0], 0, 0], [p[1], p[2], 0], [p[3], p[4], p[5]]], float).T
    return B, [(I3, np.zeros(3))], abs(np.linalg.det(B)), np.zeros(3)


def e2(p):
    L1, L2, g, c, x, y = p
    B = np.array([[L1, 0, 0], [L2 * np.cos(g), L2 * np.sin(g), 0], [0, 0, 2 * c]], float).T
    return B, powers(rz(np.pi), np.array([0, 0, c]), 2), abs(np.linalg.det(B)) / 2, np.array([x, y, 0.0])


def e3(p):
    L, c, x, y = p
    B = np.diag([L, L, 4 * c]).astype(float)
    return B, powers(rz(np.pi / 2), np.array([0, 0, c]), 4), L * L * c, np.array([x, y, 0.0])


def hexl(L, h):
    return np.array([[L, 0, 0], [L / 2, L * np.sqrt(3) / 2, 0], [0, 0, h]], float).T


def e4(p):
    L, c, x, y = p
    B = hexl(L, 3 * c)
    return B, powers(rz(2 * np.pi / 3), np.array([0, 0, c]), 3), abs(np.linalg.det(B)) / 3, np.array([x, y, 0.0])


def e5(p):
    L, c, x, y = p
    B = hexl(L, 6 * c)
    return B, powers(rz(np.pi / 3), np.array([0, 0, c]), 6), abs(np.linalg.det(B)) / 6, np.array([x, y, 0.0])


def e6(p):
    a, b, c, x, y, z = p
    al = (np.diag([1.0, -1, -1]), np.array([a, 0, 0]))
    be = (np.diag([-1.0, 1, -1]), np.array([0, b, c]))
    ga = (al[0] @ be[0], al[0] @ be[1] + al[1])
    B = np.diag([2 * a, 2 * b, 2 * c]).astype(float)
    return B, [(I3, np.zeros(3)), al, be, ga], 2 * a * b * c, np.array([x, y, z])


def ratio(model, p):
    B, cs, V, x = model(p)
    if V < 1e-9:
        return 1e9
    return V / dmin(x, B, cs) ** 3


def ratio_all(model, p):
    B, cs, V, _ = model(p)
    if V < 1e-9:
        return 1e9
    return V / dall(B, cs) ** 3


s23, s3 = np.sqrt(2.0 / 3.0), np.sqrt(3.0)
EXPLICIT = [
    ("E1  fcc primitive lattice", e1, [1, 0.5, s3 / 2, 0.5, s3 / 6, s23]),
    ("E2  hexagonal layers ABAB, c=sqrt(2/3)", e2, [1, 1, np.pi / 3, s23, -0.25, -1 / (4 * s3)]),
    ("E3  square layers, c=1/sqrt(2), x=(1/2,0)", e3, [1, 1 / np.sqrt(2), 0.5, 0]),
    ("E4  hexagonal layers ABC, c=sqrt(2/3), x=(1/3,0)", e4, [1, s23, 1 / 3.0, 0]),
    ("E5  hexagonal layers, c=sqrt(2/3), x at a deep hole", e5, [1, s23, 0.5, 1 / (2 * s3)]),
    ("E6  hcp: (2a,2b,2c)=(1,sqrt(8/3),sqrt3), x=(0,1/4,1/12) frac.", e6,
     [0.5, np.sqrt(8 / 3.0) / 2, s3 / 2, 0, np.sqrt(8 / 3.0) / 4, s3 / 12]),
    ("E6  fcc: (2a,2b,2c)=(1,sqrt2,2), x=(1/4,1/4,1/8) frac.", e6,
     [0.5, np.sqrt(2) / 2, 1.0, 0.25, np.sqrt(2) / 4, 0.25]),
    ("E6  fcc: cubic cell sqrt2, x=(0,1/4,0) frac.", e6,
     [np.sqrt(2) / 2] * 3 + [0, np.sqrt(2) / 4, 0]),
]

SEARCH = [
    ("E1", e1, [(0.5, 2.5), (-1.3, 1.3), (0.5, 2.5), (-1.3, 1.3), (-1.3, 1.3), (0.5, 2.5)]),
    ("E2", e2, [(0.5, 2.5), (0.5, 2.5), (0.9, 2.3), (0.2, 2.5), (-1.3, 1.3), (-1.3, 1.3)]),
    ("E3", e3, [(0.5, 2.5), (0.2, 2.5), (-1.3, 1.3), (-1.3, 1.3)]),
    ("E4", e4, [(0.5, 2.5), (0.2, 2.5), (-1.3, 1.3), (-1.3, 1.3)]),
    ("E5", e5, [(0.5, 2.5), (0.2, 2.5), (-1.3, 1.3), (-1.3, 1.3)]),
    ("E6", e6, [(0.3, 2.0)] * 3 + [(-1.0, 1.0)] * 3),
]


def search(model, bounds, f, seeds):
    """Returns the values of all seeds, the best parameters and the success flags of the refinement."""
    vals, best, bestp, ok = [], np.inf, None, []
    for s in range(seeds):
        r = differential_evolution(lambda p: f(model, p), bounds, seed=s, tol=1e-12,
                                   maxiter=600, popsize=20, polish=False)
        r2 = minimize(lambda p: f(model, p), r.x, method="Nelder-Mead",
                      options={"xatol": 1e-11, "fatol": 1e-13, "maxiter": 20000})
        ok.append(bool(r2.success))
        v, p = (r2.fun, r2.x) if r2.fun < r.fun else (r.fun, r.x)
        vals.append(v)
        if v < best:
            best, bestp = v, p
    return np.array(vals), bestp, ok


def fmt(p):
    return "[" + ", ".join("%.6f" % q for q in p) + "]"


if __name__ == "__main__":
    seeds = int(sys.argv[1]) if len(sys.argv) > 1 else 6
    print("Universal packing bound V/D^3 >= 1/sqrt(2) = %.9f" % BOUND)
    print("\n(1) Explicit constructions (D = 1)")
    for name, model, p in EXPLICIT:
        B, cs, V, x = model(p)
        d, n = dmin(x, B, cs, count=True)
        print("  %-62s V = %.9f  D = %.9f  V/D^3 = %.9f  images at D: %d" % (name, V, d, V / d ** 3, n))
    print("  parameter order: E1 lower-triangular basis (6); E2 L1, L2, angle, c, x, y; E3-E5 L, c, x, y; E6 a, b, c, x, y, z")
    print("\n(2) Numerical search, at least one suitable observer (%d seeds each)" % seeds)
    for name, model, bounds in SEARCH:
        v, bp, ok = search(model, bounds, ratio, seeds)
        print("  %s: min %.9f  max %.9f  min - bound = %+.2e  seeds within 1e-6 of bound: %d/%d"
              % (name, v.min(), v.max(), v.min() - BOUND, int(np.sum(np.abs(v - BOUND) < 1e-6)), seeds))
        print("      bounds %s" % bounds)
        print("      best parameters %s  refinement converged: %d/%d" % (fmt(bp), sum(ok), seeds))
    print("\n(3) Numerical search, every observer satisfies the threshold (%d seeds each)" % seeds)
    exact = {"E1": BOUND, "E2": s3 / 2, "E3": 1.0, "E4": s3 / 2, "E5": s3 / 2, "E6": 2.0}
    for name, model, bounds in SEARCH:
        nb = len(bounds) - {"E1": 0, "E6": 3}.get(name, 2)
        f = lambda m, q, nb=nb, nt=len(bounds): ratio_all(m, list(q) + [0.0] * (nt - nb))
        v, bp, ok = search(model, bounds[:nb], f, seeds)
        print("  %s: min %.9f  max %.9f  closed form %.9f  min - closed form = %+.2e"
              % (name, v.min(), v.max(), exact[name], v.min() - exact[name]))
        print("      best parameters %s  refinement converged: %d/%d" % (fmt(bp), sum(ok), seeds))
