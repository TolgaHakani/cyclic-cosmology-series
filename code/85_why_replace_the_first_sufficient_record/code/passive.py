"""Passive sampling at three thresholds, balanced on S=R*U. H85 exploratory analysis.

Each screen already satisfies R >= c. The assumed Poisson-rate mixture weights
are conditional on that screen. For a given rate t, R**t and U**t are independent
uniforms on [c**t,1] and [0,1]. The balance proof permits any dependence inside
the finite ordered candidate list provided it is independent of R given S,t.
For powers and simulations the two candidate CDFs are v**t, independently.
"""
import csv
from functools import lru_cache
from math import log
from pathlib import Path
import numpy as np
from scipy.optimize import brentq
from scipy.special import roots_legendre
from scipy.stats import binom

OUT = Path(__file__).resolve().parents[1] / "results"
C, END, D = 0.30, 0.625, 0.64
U, V = 0.30, 0.70
FIXED = ((2., 1.),)
MIX = ((1., 0.228685), (2.471254, 0.771315))
CASES = (("fixed", FIXED, 85241), ("mix", MIX, 85242))


def edge(s, t):
    return s*(1+t)/(1+D*t*s*s)


def widths(s):
    """Unnormalised conditional probabilities. Divide by log(1/s) for pi."""
    a, b, c = edge(s, U), edge(s, V), edge(s, 1.)
    return np.array([np.log(a/s), np.log(b/a), -np.log(c)])


def nodes(n):
    x, w = roots_legendre(n)
    return (x+1)/2, w/2


@lru_cache(None)
def moments(t, n, use_threshold):
    """Split the S integral where the smallest log-width changes.

    Check two forms of the inner integrals, d log(R) and (d log(R)/dh) dh.
    """
    x, w = nodes(n)
    h0 = brentq(lambda s: widths(s)[0]-widths(s)[1], C, END)
    h1 = brentq(lambda s: widths(s)[1]-widths(s)[2], C, END)
    assert C < h0 < h1 < END
    total = np.zeros(3)
    for j, (left, right) in enumerate(((C, h0), (h0, h1), (h1, END))):
        s = left+(right-left)*x
        width = widths(s)
        assert np.all(width.argmin(0) == j)
        # theta**2 S**(theta-1)/(1-c**theta) times smallest width in each arm.
        weight = (right-left)*w*3*width[j]*t*t*s**(t-1)/(1-C**t)
        total[0] += weight.sum()
        z = s[:, None]
        for i, (lo, hi) in enumerate(((0., U), (U, V))):
            if use_threshold:
                h = lo+(hi-lo)*x
                jac = (1-D*z*z)/((1+h)*(1+D*h*z*z))
                mean = ((hi-lo)*w*h**t*jac).sum(1)/width[i]
            else:
                r = edge(z, lo)*np.exp(width[i, :, None]*x)
                h = (r-z)/(z*(1-D*r*z))
                mean = (w*h**t).sum(1)
            total[i+1] += (weight*mean).sum()
    return np.array([total[0], *(total[1:]/total[0])])


def component(t):
    retain, ml, mh = moments(t, 128, False)
    # Theta non-integer at h=0 limits Gauss convergence there.
    assert np.max(abs(moments(t, 192, True)-[retain, ml, mh])) < 1e-12
    a, b = U**t, V**t
    assert 0 <= ml <= a <= mh <= b <= 1
    p = np.array([1-b, a, b-a])
    d2 = np.array([(1-b)*(1+ml), a*mh, b-a])
    j = np.array([1-b*b, a*mh, b-a])
    assert abs(p.sum()-1) < 1e-14 and d2.sum() <= 1
    assert abs(j.sum()-1-b*(1-b)+a*(1-mh)) < 1e-14
    return retain, ml, mh, p.mean(), d2.mean(), j.mean()


def design(p):
    """First non-randomized upper-tail binomial rule for size <=.05, power >=.8."""
    n = np.arange(1, 10001)
    k = binom.isf(.05, n, 1/3).astype(int)+1
    power = binom.sf(k-1, n, p)
    i = np.flatnonzero(power >= .8)[0]
    size = binom.sf(k[i]-1, n[i], 1/3)
    assert size <= .05 < binom.sf(k[i]-2, n[i], 1/3) and power[:i].max() < .8
    return n[i], k[i], size, power[i], power[:i].max()


def simulate(case, mix, seed, target):
    """Independent screen-level check. Same accepted systems for all three rules."""
    g = np.random.Generator(np.random.PCG64(seed))
    counts = np.zeros((3, 5), dtype=int)
    trials, chunk = 1000000, 25000
    for _ in range(trials//chunk):
        z, r, q, keep, x, y = g.random((6, chunk))
        t = np.where(z < mix[0][1], mix[0][0], mix[-1][0])
        r = (C**t + (1-C**t)*r)**(1/t)
        s = r*q**(1/t)
        eligible = (s >= C) & (s < END)
        r, s, t, keep, x, y = (v[eligible] for v in (r, s, t, keep, x, y))
        h = (r-s)/(s*(1-D*r*s))
        a, b = x**(1/t), y**(1/t)
        masks = (h < U, (h >= U) & (h <= V), h >= 1.)
        width = widths(s)
        cutoff = width.min(0)
        outputs = (a, np.where((a<=h) & (b>h), b, a), np.where(b>np.maximum(a,h), b, a))
        for i, flag in enumerate(masks):
            take = flag & (keep*width[i] < cutoff)
            counts[i, 0] += take.sum()
            counts[i, 1] += (take & (t == mix[0][0])).sum()
            for col, val in enumerate(outputs, start=2):
                event = (val>V, val<=U, (val>U) & (val<=V))[i]
                counts[i, col] += (take & event).sum()
    total = counts.sum(0)
    estimates = np.array([total[0]/trials, *list(total[2:]/total[0])])
    assert np.max(abs(estimates-target)) < .005
    assert np.max(abs(counts[:,0]/trials-target[0]/3)) < .002
    return [[case, seed, trials, arm, *row]
            for arm, row in zip(("L", "H", "C", "all"), [*counts, total])]


def save(name, columns, rows):
    with open(OUT/(name+".csv"), "w", newline="", encoding="utf-8") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(columns.split())
        for row in rows:
            writer.writerow([format(x, ".12g") if isinstance(x, (float, np.floating)) else x for x in row])


if __name__ == "__main__":
    OUT.mkdir(exist_ok=True)
    components, results, checks = [], [], []
    for case, mix, seed in CASES:
        assert abs(sum(w for _, w in mix)-1.) < 1e-15
        vals = [component(t) for t, _ in mix]
        retained = sum(w*row[0] for (_, w), row in zip(mix, vals))
        rates = np.zeros(3)
        for (t, w), row in zip(mix, vals):
            wt = w*row[0]/retained
            components.append([case, t, w, wt, *row])
            rates += wt*np.array(row[3:])
        n, k, size, power, previous = design(rates[2])
        results.append([case, retained, *rates, 3*rates[2]-1, n, k, size, power, previous,
                        binom.sf(k-1, n, rates[1]), n/retained])
        checks.extend(simulate(case, mix, seed, np.array([retained, *rates])))
    save("passive_components", "case theta prior_weight retained_weight retention m_L m_H p_P p_D2 p_J", components)
    save("passive", "case retention p_P p_D2 p_J gap_J n cutoff size power best_power_smaller_n reject_D2 mean_screened", results)
    save("passive_check", "case seed screens_total arm retained first_rate_count P_count D2_count J_count", checks)
    print("Balanced passive samples verified at two quadrature orders and by two independent screen simulations.")
