"""Phase MMSE. Exact decimal inputs, direct sign sums, and a two-angle check."""
import csv
from fractions import Fraction as F
from itertools import product
from math import comb, sqrt
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]


def weights(row):
    c, g, d, p = (F(row[key]) for key in ('c', 'b_over_1mc', 'd', 'p'))
    assert 0 < c < F(1, 2) and 0 < g < 1 and p > 0
    return [d + p * (g + (1-g)*c**j) for j in reversed(range(int(row['n'])))]


def full_retention(w, W, upper):
    n = len(w)
    mean = sum(w) / n
    spread = sum(abs(x-mean) for x in w) / mean
    # For unbalanced signs, A=sum(w*s) and B=sum(s) have the same sign.
    # Distinct axis pairs give distinct ellipses; only the ratio A/B matters.
    assert 0 <= spread < 1
    exact = F(0)
    if n % 2 == 0:
        # Direct counting on B=0: signed sum for each distinct pair i,j.
        k = n//2
        count = comb(n, k)
        cross = count - 4*comb(n-2, k-1)
        exact = (count*W + cross*(sum(w)**2-W)) / (2**n*W)
        assert exact == F(count*n, 2**n*(n-1)) * upper
    if n <= 7:
        hidden, ellipses = F(0), {}
        for signs in product((-1, 1), repeat=n):
            A, B = sum(s*x for s, x in zip(signs, w)), sum(signs)
            if B == 0:
                hidden += A*A
            else:
                assert A*B > 0
                axes = (abs(A), abs(B))
                assert ellipses.setdefault(axes, A/B) == A/B
        assert hidden / (2**n * W) == exact
        assert 2*len(ellipses) == 2**n - (comb(n, n//2) if n % 2 == 0 else 0)
    return spread, exact


def two_angles(a, b, W):
    # Periodic quadrature is exact in real arithmetic for the low harmonics here.
    u = 2*np.pi*np.arange(32)/32
    s, c = np.sin(u), np.cos(u)
    x, y, z = a*c[:, None]+b*c, s[:, None]+s, a*s[:, None]+b*s
    jac = -a*s[:, None]*c + b*c[:, None]*s
    G = x*jac
    for i in range(5):
        for j in range(5-i):
            term = G*x**i*y**j
            assert abs(term.mean()) <= 1.e-13 * np.max(abs(term))
    cross = a*b*(b-a)/4
    norm = (a**4+6*a*a*b*b+b**4)/16
    assert np.isclose((G*z).mean(), cross, rtol=1.e-10, atol=0)
    assert np.isclose((G*G).mean(), norm, rtol=1.e-12, atol=0)
    # (+pi/4,-pi/4) and its negative on the two independent last axes.
    i, j = 4, 28
    assert np.allclose([x[i,j],y[i,j]], [x[j,i],y[j,i]], atol=1.e-13)
    assert np.allclose([jac[i,j],jac[j,i]], [-(a+b)/2,(a+b)/2])
    assert np.isclose(abs(z[i,j]-z[j,i]), sqrt(2)*abs(a-b), rtol=1.e-10, atol=0)
    return (a+b)/2, sqrt(2)*abs(a-b), 2*cross**2/(W*norm)


def check(row):
    w = weights(row)
    n, W = len(w), sum(x*x for x in w)
    upper = 1-sum(w)**2/(n*W)
    spread, exact = full_retention(w, W, upper)
    jac, dz, gain = ('', '', 0.)
    if n >= 2:
        assert w[-2] != w[-1]
        jac, dz, gain = two_angles(float(w[-2]), float(w[-1]), float(W))
    blocks = []
    for i in range(n):
        for j in range(i+2, n+1, 2):
            m = j-i
            dev = sum(x*x for x in w[i:j]) - sum(w[i:j])**2/m
            coeff = F(comb(m, m//2)*m, 2**m*(m-1)) * dev/W
            blocks.append((m, int(i>0)+int(j<n), float(coeff)))
    for r in (0., .25, .5, .8, .95, 1.):
        L = sum(r**(m-1)*(1-r)**k*d for m,k,d in blocks)
        q = (1-r)**min(n-1, 2) if n > 1 else 0.
        bound = L+q*gain
        assert 0 <= bound <= float(upper)*(1+1.e-12)
        if r == 1:
            assert np.isclose(bound, float(exact), rtol=1.e-12, atol=0)
        elif n > 1:
            assert bound > 0
        yield [n,r,float(spread),jac,dz,q,L,q*gain,bound,float(upper),float(exact)]


if __name__ == '__main__':
    (ROOT/'results').mkdir(exist_ok=True)
    with (ROOT/'data/input64.csv').open() as f:
        rows = [v for row in csv.DictReader(f) for v in check(row)]
    with (ROOT/'results/phase_check.csv').open('w', newline='') as f:
        writer = csv.writer(f, lineterminator='\n')
        writer.writerow('n r spread abs_jac delta_z q L_reflection gain L_total upper mmse_at_r1'.split())
        for row in rows:
            writer.writerow([format(x, '.12g') if isinstance(x,float) else x for x in row])
    print('Phase bounds, sign sums and two-angle moments verified:', len(rows), 'rows')
