"""Sections 17 and 18. Console-only checks. Run python -B analitik.py."""
import numpy as np
from scipy.special import roots_legendre
from dinamik import bg, solve


def check(n, eps, delta=.025):
    z, w = roots_legendre(n)
    k = eps / (1 + 2 * delta / 3)
    sine, r, warp, a, _, f, v, _, curvature = bg(z, delta, eps)
    area = w * r / sine
    norm = area @ warp**2
    leading = 4 * k**2 * (area @ r**2) / area.sum()
    eigen = solve(32, delta, eps)[0][0].real
    c = 4 * k**2 * (area @ (r / warp)**2) / norm

    def kinetic(h):
        return (warp**2 / (warp**2 + np.asarray(h)[..., None])**2) @ area / norm

    def ratio(amp):
        assert 0 < amp < (1-eps)**2
        h = amp * np.cos(np.pi * (z + 1) / 2)
        return .5 * w @ np.sqrt(kinetic(h) / kinetic(0.))

    for h in [-.1, -.01, 0., .01, .1]:
        s2 = warp**2 + h
        ap = k * r * warp / s2
        bp = a - ap
        u = area @ (s2**2 * (f - curvature - 4*ap*bp - 6*ap**2 + warp**2*v/s2)) / norm
        assert abs(u-.5*c*h*h) < 1.e-12
    return np.array([leading/eps**2, leading, eigen, c, kinetic(0.), c/kinetic(0.),
                     100*(c/kinetic(0.)/eigen - 1), ratio(.01), ratio(.1)])


if __name__ == '__main__':
    print('eps leading_per_eps2 leading eigen C G0 C/G0 percent_error T01/T0 T10/T0')
    for eps in (.01, .2):
        row = check(200, eps)
        np.testing.assert_allclose(check(100, eps), row, atol=1.e-11, rtol=1.e-11)
        print(eps, *(f'{x:.12g}' for x in row))
