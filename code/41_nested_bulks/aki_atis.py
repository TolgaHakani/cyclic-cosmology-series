"""Paper 41 - second numerical method for the lightest inter-pair graviton:
shooting in (psi, q = b^5 psi'), stable for widely separated pairs.
    psi' = q / b^5 ,   q' = -mu^2 b^3 psi ,   q(-d1) = 0 , find mu with q(d2) = 0.
kappa = 1, b = cosh z / cosh d1.
"""
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq


def qend(mu, d1, d2):
    B = 1 / np.cosh(d1)
    f = lambda z, s: [s[1] / (B * np.cosh(z))**5, -mu**2 * (B * np.cosh(z))**3 * s[0]]
    sol = solve_ivp(f, [-d1, d2], [1.0, 0.0], rtol=1e-12, atol=1e-30, method="Radau")
    return sol.y[1, -1]


def two_well(d1, d2):
    om = np.cosh(d2) / np.cosh(d1)
    return np.sqrt(256 / np.pi * (1 + om**-3)) * np.exp(-2.5 * d1), om


if __name__ == "__main__":
    for d1, d2 in [(8, 5), (5, 8), (10, 7), (12, 12)]:
        est, om = two_well(d1, d2)
        xs = np.linspace(np.log(est) - 3, np.log(est) + 3, 61)
        v = [qend(np.exp(x), d1, d2) for x in xs]
        r = [brentq(lambda x: qend(np.exp(x), d1, d2), xs[i], xs[i + 1])
             for i in range(60) if np.sign(v[i]) != np.sign(v[i + 1])]
        print(f"d1={d1} d2={d2} omega={om:.3e}  flux-shooting mu1={np.exp(r[0]):.4e}  two-well={est:.4e}")
