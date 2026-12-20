"""H87 supplementary check. Run with python3 -B code/one_axis.py.

Each system has a uniform initial phase U. Given all phases, the four
independent signs X have means m + b cos(theta). Choose one schedule
independently per system with probability abs(weight)/8. Y is the sign of
its weight times the product of its four readings. All arithmetic is exact.

The walk has iid phase increments modulo 2 pi, independent of U. For the
null, their first Fourier coefficient is real. The second may be complex
(the design cancels it). Refreshing to a uniform phase with probability
1-r has the same law as iid increments zero with probability r, uniform
otherwise. The clock instead uses U+j*Omega, where one frequency is held
throughout a system. To match walk marginals through three readings,
Omega has cosine moments r**abs(k), independently of U. The comparison
requires a single cosine readout with stable m,b and distinct times.
A shared initial phase across systems, nonrandom schedule assignment or
repeated overlapping windows need a separate sampling analysis. Directed
iid drift can imitate a clock. This does not identify a unique cause.
"""
import csv
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, product
from pathlib import Path

SCHEDULES = {(1, 1, 5): 1, (2, 3, 2): 1, (3, 1, 3): 2,
             (1, 3, 3): -1, (2, 1, 4): -3}
SIGNS = (-1, 1)


def times(gaps):
    a, d, c = gaps
    return 0, a, a+d, a+d+c


def column(gaps):
    """All pair-lag counts and middle-gap indicators at common span L."""
    L = sum(gaps)
    diffs = [j-i for i, j in combinations(times(gaps), 2)]
    return ([diffs.count(j) for j in range(1, L+1)] +
            [int(gaps[1] == j) for j in range(1, L-1)])


def rank(columns):
    basis = {}
    for col in columns:
        v = list(map(F, col))
        for j in range(len(v)):
            if not v[j]:
                continue
            if j not in basis:
                basis[j] = [x/v[j] for x in v]
                break
            v = [x-v[j]*y for x, y in zip(v, basis[j])]
    return len(basis)


def design():
    # Minimality only among these two matching constraints at fixed L,
    # integer gaps, with reflected schedules identified.
    for L, expected in zip(range(3, 8), [(1, 1), (2, 2), (4, 4), (6, 6), (9, 7)]):
        cols = [column((a, L-a-c, c)) for a in range(1, L)
                for c in range(a, L-a)]
        assert (len(cols), rank(cols)) == expected
    for arm in SIGNS:
        draws = [g for g, w in SCHEDULES.items() for _ in range(arm*w)]
        assert len(draws) == 4 and all(sum(g) == 7 for g in draws)
        assert list(map(sum, zip(*(column(g) for g in draws)))) == [
            4, 3, 5, 4, 3, 1, 4, 3, 0, 1, 0, 0]
    # Three balanced sign pairs contribute frequencies a+c, a+2d+c, |a-c|.
    spectrum = [0]*15
    for (a, d, c), w in SCHEDULES.items():
        for k in (a+c, a+2*d+c, abs(a-c)):
            spectrum[k] += w
    assert spectrum == [3, 0, -4, 0, 1]+[0]*10


def cheb(k, z):
    """cos(k*omega) via the first-kind Chebyshev recurrence, z=cos(omega)."""
    a, b = F(1), z
    for _ in range(abs(k)):
        a, b = b, 2*z*b-a
    return a


@lru_cache(None)
def phase_moment(t, model, r, z):
    """Direct uniform-U Fourier expansion of the product of cosines.
    z is the cosine of the fixed frequency or of the walk drift per step.
    The walk's nonzero increment harmonics are r exp(i*k*omega).
    """
    total = F(0)
    for signs in product(SIGNS, repeat=len(t)):
        if sum(signs):                  # integrating over U kills this term
            continue
        k = sum(j*s for j, s in zip(t, signs))
        if model == 'clock':
            term = r**abs(k)           # frequency drawn once per system
        elif model == 'fixed':
            term = cheb(k, z)          # conditional on the fixed frequency
        else:
            assert model == 'walk'
            # For every step, sum frequencies of all later readings.
            n = sum((v-u) for i, (u, v) in enumerate(zip(t, t[1:]), 1)
                    if sum(signs[i:]) != 0)
            term = r**n * cheb(k, z)   # product over independent increments
        total += term
    return total / 2**len(t)


def law(t, model, r, z, m, b):
    """Expand E[product_i (1 + x_i*(m+b*cos(theta_i)))/2]."""
    assert abs(m)+abs(b) <= 1
    n = len(t)
    terms = [(mask, phase_moment(tuple(t[i] for i in mask), model, r, z))
             for j in range(0, n+1, 2) for mask in combinations(range(n), j)]
    p = {}
    for x in product(SIGNS, repeat=n):
        mass = F(0)
        for mask, val in terms:
            for i in range(n):
                val *= x[i]*b if i in mask else 1+x[i]*m
            mass += val
        p[x] = mass/2**n
    assert min(p.values()) >= 0 and sum(p.values()) == 1
    return p


def prob(model, r, z, m, b):
    ans = F(0)
    for gaps, w in SCHEDULES.items():
        for (x1, x2, x3, x4), p in law(times(gaps), model, r, z, m, b).items():
            if w*x1*x2*x3*x4 > 0:
                ans += abs(w)*p/8
    return ans


def main():
    design()
    rows = []
    for r, (m, b) in product((F(0), F(1, 2), F(4, 5), F(1)),
                              ((F(0), F(1)), (F(1, 5), F(3, 5)), (F(1, 3), F(0)))):
        for j in (1, 2, 3):
            for t in combinations(range(8), j):
                assert law(t, 'clock', r, None, m, b) == law(t, 'walk', r, F(1), m, b)
        p0 = prob('walk', r, F(1), m, b)
        p1 = prob('clock', r, None, m, b)
        assert p0 == F(1, 2)
        assert p1-p0 == b**4*(1-r*r)*(3-r*r)/128
        x = (0, 1, 2, 3)
        gap = phase_moment(x, 'clock', r, None)-phase_moment(x, 'walk', r, F(1))
        assert gap == (1-r)*(1+r-r**3)/8
        for z in (F(-1), F(-1, 3), F(0), F(1, 2), F(1)):
            pc = prob('fixed', r, z, m, b)
            assert pc-p0 == b**4*(1-z*z)**2/16
            # Counterexample: a walk with a nonzero drift also has a signal.
            pd = prob('walk', r, z, m, b)
            c2 = 2*z*z-1
            assert pd-p0 == b**4*r**4*(1-c2)*(1+r*r*(1-2*c2))/128
            if z == 0:
                rows.append([r, m, b, p0, p1, pc, pd])
    dst = Path(__file__).resolve().parents[1]/'results'/'one_axis.csv'
    dst.parent.mkdir(exist_ok=True)
    with dst.open('w', encoding='utf-8', newline='') as f:
        w = csv.writer(f, lineterminator='\n')
        w.writerow('r m b P_walk P_clock_redrawn P_clock_fixed_pi_over_2 P_walk_drift_pi_over_2'.split())
        w.writerows(rows)
    print('Exact checks passed. 5 schedules, 12 parameter sets, 84 subsets each.')


if __name__ == '__main__':
    main()
