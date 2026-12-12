"""Paper 41 - graviton spectrum along the 'pair' direction z (shooting).

Two pairs sit on end-of-world 4-branes at z = -d1 (ours) and z = +d2, with
b(z) = B cosh(z) between them (kappa = 1, minimum at z = 0, B = 1/cosh d1 so
that b = 1 on our pair). Transverse-traceless modes obey
    psi'' + 5 tanh(z) psi' + (nu^2 / cosh^2 z) psi = 0 ,  nu = mu / B,
with psi'(-d1) = psi'(d2) = 0 and weight b^3. On a pair the lightest 4D
graviton of the tower with slice mass mu has m^2 = mu^2/2 in that pair's own
metric (flat y-profile), so on our pair m1 = mu1/sqrt2.
Yukawa strength relative to Newton for matter on pair i:
    alpha_1(i) = psi_1(z_i)^2 / psi_0^2 .
Two-well estimate (checked below):
    mu1^2 ~ (256/pi) (1 + omega^-3) e^{-5 d1},  alpha_1(ours) ~ omega^3,
with omega = cosh d2 / cosh d1 the clock-rate ratio (other/ours).
"""
import numpy as np
from scipy.integrate import solve_ivp, quad
from scipy.optimize import brentq


def shoot(nu, d1, d2):
    f = lambda z, s: [s[1], -5 * np.tanh(z) * s[1] - nu**2 / np.cosh(z)**2 * s[0]]
    sol = solve_ivp(f, [-d1, d2], [1.0, 0.0], rtol=1e-11, atol=1e-14,
                    method="DOP853", dense_output=True)
    return sol


def first_mode(d1, d2):
    g = lambda lnnu: shoot(np.exp(lnnu), d1, d2).y[1, -1]
    grid = np.linspace(-25, 4, 600)
    vals = [g(x) for x in grid]
    for i in range(len(grid) - 1):
        if np.sign(vals[i]) != np.sign(vals[i + 1]):
            lnnu = brentq(g, grid[i], grid[i + 1], xtol=1e-12)
            return np.exp(lnnu)
    return np.nan


def mode_and_couplings(d1, d2):
    B = 1 / np.cosh(d1)
    nu = first_mode(d1, d2)
    sol = shoot(nu, d1, d2)
    w = lambda z: (B * np.cosh(z))**3
    norm = quad(lambda z: w(z) * sol.sol(z)[0]**2, -d1, d2, limit=400)[0]
    W = quad(w, -d1, d2, limit=400)[0]
    psi_l, psi_r = sol.sol(-d1)[0], sol.sol(d2)[0]
    a_ours = psi_l**2 / norm * W
    a_other = psi_r**2 / norm * W
    return nu * B, a_ours, a_other


if __name__ == "__main__":
    print(" d1  d2  omega       mu1/kappa   two-well    alpha1(ours) omega^3   alpha1(other)")
    for d1, d2 in [(2, 2), (4, 4), (6, 6), (6, 3), (8, 5), (5, 8), (10, 7)]:
        om = np.cosh(d2) / np.cosh(d1)
        mu1, ao, aw = mode_and_couplings(d1, d2)
        est = np.sqrt(256 / np.pi * (1 + om**-3)) * np.exp(-2.5 * d1)
        print(f"{d1:3} {d2:3}  {om:9.3e}  {mu1:10.3e}  {est:10.3e}  {ao:10.3e}  {om**3:9.3e}  {aw:10.3e}")
