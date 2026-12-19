"""Independent finite transport check for ordered control and low-arm scores.

The LP minimizes the mass outside the allowed pairs (x=y or x<=a<y).
All marginals are integer counts with common total N. The optimal cost is
checked in counts, then divided by N for the displayed phase distances.
No thresholds or simulation decisions are tuned by these diagnostics.
"""
import csv
from itertools import product
from pathlib import Path
from functools import lru_cache

import numpy as np
from scipy.optimize import linprog

OUT = Path(__file__).resolve().parents[1] / "results" / "transport.csv"


@lru_cache(None)
def constraints(size, low):
    # Categories 0,...,low-1 include the threshold. Flatten coupling by row.
    i, j = np.indices((size, size))
    valid = (i == j) | ((i < low) & (j >= low))
    # Drop the redundant final column sum; check it after solving.
    row = np.repeat(np.eye(size), size, axis=1)
    col = np.tile(np.eye(size), (1, size))
    return (~valid).astype(int).ravel(), np.vstack((row, col[:-1]))


def check(p, q, low):
    """Compare the LP with the formula and a constructive diagonal matching."""
    p, q = np.asarray(p, dtype=int), np.asarray(q, dtype=int)
    assert p.ndim == 1 and p.shape == q.shape and 0 <= low <= p.size
    assert np.all(p >= 0) and np.all(q >= 0) and p.sum() == q.sum() > 0
    cost, eq = constraints(p.size, low)
    sol = linprog(cost, A_eq=eq, b_eq=np.r_[p, q[:-1]],
                  bounds=(0, None), method="highs")
    if not sol.success:
        raise RuntimeError(sol.message)
    plan = sol.x.reshape(p.size, p.size)
    assert np.min(plan) >= -1e-8
    assert np.max(np.abs(plan.sum(axis=1) - p)) < 1e-8
    assert np.max(np.abs(plan.sum(axis=0) - q)) < 1e-8
    excess_high = np.maximum(p[low:] - q[low:], 0).sum()
    deficit_low = np.maximum(q[:low] - p[:low], 0).sum()
    sharp = int(max(excess_high, deficit_low))
    common = np.minimum(p, q)
    upward = min((p - common)[:low].sum(), (q - common)[low:].sum())
    assert p.sum() - common.sum() - upward == sharp
    assert abs(sol.fun - sharp) < 1e-8, (p, q, low, sol.fun, sharp)
    return sharp, int(excess_high), int(deficit_low)


def exhaustive():
    # Every pair of 3-category histograms with four observations per arm.
    vectors = [v for v in product(range(5), repeat=3) if sum(v) == 4]
    for low in (1, 2):
        for p, q in product(vectors, repeat=2):
            yield p, q, low


def random_cases():
    rng = np.random.Generator(np.random.PCG64(850204))
    for size in (2, 3, 5, 8, 12):
        for n in (3, 100):
            for _ in range(50):
                p, q = rng.multinomial(n, np.ones(size) / size, size=2)
                yield p, q, int(rng.integers(1, size))


def phase(delta):
    """Uniform control. Coarsen [0,a] to one bin and split above a at both kinks.

    For J and U2=(U1+d) mod 1, P(L<=t)=K_d(t) for t>=a. The low bin
    has no positive Q-P inside because L<=a implies L=U1. All breakpoints
    are exact hundredths. The high-bin distance is therefore uncoarsened.
    """
    a = 9
    def K(t):
        return max(t - delta, 0) + max(t + delta - 100, 0)
    edges = sorted({0, a, max(a, delta), max(a, 100 - delta), 100})
    p = np.diff(edges)
    q = np.diff([K(x) for x in edges])
    # Direct enumeration of 100 open subintervals via their midpoints.
    u = np.arange(1, 200, 2)
    v = (u + 2 * delta) % 200
    selected = np.where(v > np.maximum(u, 2 * a), v, u)
    assert np.array_equal(np.histogram(selected, bins=2 * np.array(edges))[0], q)
    assert check(p, q, 1)[0] == max(0, min(delta, 100 - delta) - a)
    return p, q, 1


def summarize(name, series, label=""):
    cases = matches = zeros = compatible = high = low = ties = 0
    largest = 0.
    for p, q, split in series:
        cases += 1
        sharp, h, l = check(p, q, split)
        matches += 1
        zeros += int(min(p) == 0 or min(q) == 0)
        compatible += int(sharp == 0)
        high += int(h > l)
        low += int(l > h)
        ties += int(l == h)
        largest = max(largest, sharp / sum(p))
    assert high + low + ties == cases
    return [name, label, cases, matches, zeros, compatible, high, low, ties,
            format(largest, ".10g")]


def main():
    rows = [summarize("exhaustive", exhaustive()),
            summarize("random", random_cases())]
    # Under independent uniform candidates the low output CDF is t^2 for
    # t>=a. The grid {0,.09,.5,1} captures all sign changes above a.
    rows.append(summarize("independent_J", [([900, 4100, 5000],
                                               [81, 2419, 7500], 1)]))
    assert rows[-1][-1] == "0.1681"
    cases = [phase(d) for d in range(101)]
    rows.append(summarize("phase_grid", cases))
    for d in (0, 5, 9, 10, 15, 20, 25, 30, 40, 50, 70, 91, 100):
        rows.append(summarize("phase_example", [cases[d]], f"{d / 100:.2f}"))
    OUT.parent.mkdir(exist_ok=True)
    with OUT.open("w", newline="", encoding="utf-8") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(("family", "d", "cases", "lp_matches", "with_zero_cell",
                    "zero_distance", "high_larger", "low_larger", "tied",
                    "max_distance"))
        w.writerows(rows)
    print(f"Transport: {sum(row[2] for row in rows[:4])} cases verified; "
          "phase examples repeat grid rows.")


if __name__ == "__main__":
    main()
