"""Exact four-preparation trace distance and signed Pauli tests.

Only standard Python is needed. The state calculation enumerates all histories
of retentions, phase resets, flips and redraws. The independent readout
calculation propagates the product of measured signs backwards as a Fourier
polynomial. No fitted parameters, truncation or floating-point arithmetic.
"""
import csv
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import combinations, product
from pathlib import Path

OUT = Path(__file__).resolve().parents[1] / "results"
S, Q = F(9, 10), F(4, 5)
TYPES = ("hold", "redraw", "flip")
WORDS = ("YXYX", "YXXY", "XXXX", "YYXX")
BITS = list(product((0, 1), repeat=4))
BAL = [k for k in product((-1, 0, 1), repeat=4) if not sum(k)]
QPOW = [Q**j for j in range(64)]


def state_moments(t, mode, a):
    # Integer step weights in units of 1/40. H, R, F all refresh the phase.
    wr = int(4*a) if mode == "redraw" else 0
    wf = int(2*a) if mode == "flip" else 0
    weights = {"K": 36, "H": 4-wr-wf, "R": wr, "F": wf}
    steps = [event for event in weights if weights[event]]
    classes = Counter()
    for events in product(steps, repeat=t[-1]):
        # For each date record (uniform phase label, frequency label,
        # signed number of steps since this uniform phase was drawn).
        history = [(0, 0, 0)]
        phase = freq = age = 0
        direction = mass = 1
        for event in events:
            mass *= weights[event]
            if event == "K":
                age += 1
            else:
                phase += 1
                age = 0
                if event == "F":
                    direction *= -1
                if event == "R":
                    freq += 1
                    direction = 1
            history.append((phase, freq, direction*age))
        classes[tuple(history[j] for j in t)] += mass
    denominator = 40**t[-1]
    assert sum(classes.values()) == denominator
    hist = {k: Counter() for k in BAL}
    for records, mass in classes.items():
        # Each uniform phase must have zero net Fourier index. Independent
        # frequencies integrate to q raised to the sum of absolute indices.
        for k in BAL:
            phi = [0]*(records[-1][0]+1)
            omega = [0]*(records[-1][1]+1)
            for (p, f, signed_age), j in zip(records, k):
                phi[p] += j
                omega[f] += signed_age*j
            if not any(phi):
                hist[k][sum(map(abs, omega))] += mass
    return {k: sum((n*QPOW[j] for j, n in bins.items()), F(0))/denominator
            for k, bins in hist.items()}


def state(moments, v):
    rho = {}
    for i, row in enumerate(BITS):
        for j, col in enumerate(BITS):
            k = tuple(x-y for x, y in zip(row, col))
            rho[i, j] = v**sum(map(abs, k))*moments.get(k, F(0))/16
    assert sum(rho[i, i] for i in range(16)) == 1
    assert all(rho[j, i] == x for (i, j), x in rho.items())
    return rho


def direct_sign(t, mode, a, word):
    # Conditional product of four unit-visibility signs, prior to any
    # integration over the angles. Carry the common i^{-#Y} separately.
    pr = a if mode == "redraw" else F(0)
    pf = a/2 if mode == "flip" else F(0)
    ph = 1-pr-pf
    poly = {(0, 0): F(1)}
    for j in reversed(range(t[-1]+1)):
        for date, op in zip(t, word):
            if date != j:
                continue
            terms = defaultdict(F)
            for (m, n), coef in poly.items():
                terms[m+1, n] += coef/2
                terms[m-1, n] += (1 if op == "X" else -1)*coef/2
            poly = terms
        if j == 0:
            break
        terms = defaultdict(F)
        for (m, n), coef in poly.items():
            terms[m, n+m] += S*coef
            if m == 0:
                terms[0, n] += (1-S)*ph*coef
                terms[0, -n] += (1-S)*pf*coef
                terms[0, 0] += (1-S)*pr*coef*QPOW[abs(n)]
        poly = terms
    assert word.count("Y") % 2 == 0
    return (-1)**(word.count("Y")//2)*sum(
        coef*QPOW[abs(n)] for (m, n), coef in poly.items() if m == 0)


def pauli_trace(rho, word):
    # Independently read the same product from the full 16 by 16 matrix.
    return (-1)**(word.count("Y")//2)*sum(
        rho[i, 15-i]*(-1)**sum(x for x, op in zip(row, word) if op == "Y")
        for i, row in enumerate(BITS))


def trace_distance(rho, other):
    edges = [(i, j, x-other[i, j]) for (i, j), x in rho.items()
             if i <= j and x != other[i, j]]
    # For these two models, nonzero upper-triangle entries were determined
    # by the enumerated matrices, not prescribed beforehand. Disjoint real
    # off-diagonal pairs give independent eigenvalues +/- their magnitudes.
    assert all(i != j for i, j, _ in edges)
    assert len({k for i, j, _ in edges for k in (i, j)}) == 2*len(edges)
    assert {(i, j) for i, j, _ in edges} <= {(5, 10), (6, 9)}
    return sum((abs(x) for _, _, x in edges), F(0)), len(edges)


def main():
    rows = []
    for d, g, a in product((1, 2, 3), (0, 1, 2), (F(1, 2), F(1))):
        t = (0, d, d+g, 2*d+g)
        moments = {m: state_moments(t, m, a) for m in TYPES}
        signs = {m: [direct_sign(t, m, a, w) for w in WORDS] for m in TYPES}
        for v in (F(1), F(4, 5)):
            rho = {}
            probs = {}
            for m in TYPES:
                assert moments[m][1, 1, -1, -1] == S**(2*d+g)*Q**(2*d+2*g)
                rho[m] = state(moments[m], v)
                values = [v**4*x for x in signs[m]]
                assert values == [pauli_trace(rho[m], w) for w in WORDS]
                u, w, x, y = values
                # Flip the product sign only for YXXY. Mix the two settings
                # for each contrast with probability 1/2 per setting.
                probs[m] = (F(1, 2)+(u-w)/4, F(1, 2)+(x+y)/4)
                assert all(0 <= p <= 1 for p in probs[m])
            for l, r in combinations(TYPES, 2):
                dist, blocks = trace_distance(rho[l], rho[r])
                td, tb = [abs(x-y) for x, y in zip(probs[l], probs[r])]
                assert dist == max(td, tb)
                assert (dist > 0) == (g > 0)
                best = "tie" if td == tb else ("D" if td > tb else "B")
                rows.append([d, g, a, v, l, r, blocks, dist, td, tb, best,
                             (1+dist)/2])
    OUT.mkdir(exist_ok=True)
    with (OUT/"trace.csv").open("w", newline="", encoding="utf-8") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow("d g a v left right blocks trace_distance TV_D TV_B best equal_prior_success".split())
        w.writerows(rows)
    print("Verified %d exact trace distances against independent Pauli probabilities." % len(rows))


if __name__ == "__main__":
    main()
