"""Sönümlü genlik / decaying amplitude: eps(x) = eps0 exp(-gamma x), x = ln a.
F(x) = int_0^x eps(u) sin^2(om u + ph) du (closed form); rho_DE/rho_DE0 = exp(-3F)."""
import numpy as np

def F(x, e0, om, ph, g):
    x = np.asarray(x, float)
    if g == 0:
        return e0 * (x / 2 - (np.sin(2*om*x + 2*ph) - np.sin(2*ph)) / (4*om))
    z = 2j*om - g
    osc = np.real(np.exp(2j*ph) * (np.exp(z*x) - 1) / z)
    return e0 * ((1 - np.exp(-g*x)) / (2*g) - 0.5*osc)

def F_num(x, e0, om, ph, g, n=200001):
    u = np.linspace(0, x, n); y = e0*np.exp(-g*u)*np.sin(om*u+ph)**2
    return np.trapezoid(y, u)

if __name__ == '__main__':
    rng = np.random.default_rng(3); worst = 0
    for _ in range(200):
        e0, om, ph, g = rng.uniform(0, 1.3), rng.uniform(0.5, 20), rng.uniform(0, np.pi), rng.uniform(0, 1)
        x = rng.uniform(-2, 8)
        a, b = F(x, e0, om, ph, g), F_num(x, e0, om, ph, g)
        worst = max(worst, abs(a - b) / max(1e-12, abs(b)))
    print('max rel. error closed form vs quadrature over 200 random cases: %.2e' % worst)
    print('gamma->0 limit:', F(1.3, 0.4, 2.0, 0.7, 1e-9), F(1.3, 0.4, 2.0, 0.7, 0.0))
