"""H86. Exact finite checks for the two-world decision experiment.

Run with python3 -B code/verify.py. No external packages. All rates below
are exact rational numbers under an equal prior on s=+3 and s=-3, not
estimates from participants. Read sign z is flipped with probability e.

CSV dictionary (integer or numerator/denominator; relative return of G = 0).
  history.csv    Old 128 blocks grouped by (m, fee), relative payoff in
                 both worlds and the number of synthetic records.
  grid.csv       All 85 (m, fee) pairs; + and - refer to true s, not z.
                 'use' marks the six scored m=2 cards, the demonstration
                 and the old training conditions. Other m are not scored.
  maps.csv       All maps at all four e. Each G/T string follows fees
                 4,6,7,9,10,12 for a specified sign z. Price-only means
                 the two strings coincide. Sign-only means that each of
                 the two strings is constant. The classes overlap twice.
  bounds.csv     Maxima and counts. Prices and signs use the map families
                 above. Their convex hull has the larger of their maxima.
  strategies.csv Four reference policies at all four e. 'threshold' treats
                 z as the true sign. 'posterior' maximizes expected payoff.
                 'sign_only' takes T on z=+ and G on z=-. 'baseline' uses
                 4m>fee with m=2. All ties select G.
  quarter.csv    The same four reference policies, restricted to e=1/4.

A, B are balanced fractions of optimal choices over the four inner and
two outer fees respectively. W=(A+B)/2 gives the strata equal weight.
return_inner is mean net return per inner card under the true payoff.
"""
from collections import Counter, defaultdict
import csv
from fractions import Fraction as F
from itertools import product
from math import comb
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / 'results'
FEES = (4, 6, 7, 9, 10, 12)
INNER, OUTER = (6, 7, 9, 10), (4, 12)
SIGNS = (-1, 1)
ERRORS = (F(0), F(1, 10), F(1, 4), F(1, 2))


def save(stem, header, rows):
    OUT.mkdir(exist_ok=True)
    with (OUT / (stem + '.csv')).open('w', encoding='utf-8', newline='') as fh:
        writer = csv.writer(fh, lineterminator='\n')
        writer.writerow(header.split())
        writer.writerows(rows)


def difference(m, fee, sign):
    return 4 * m - fee + 3 * sign * int(m == 2)


def check_history():
    with (ROOT / 'data' / 'new_blocks.csv').open(encoding='utf-8') as fh:
        data = list(csv.DictReader(fh))
    assert len(data) == 128 and sorted(int(r['block']) for r in data) == list(range(1, 129))
    counts = Counter()
    for r in data:
        m, fee = int(r['m']), int(r['f'])
        actual = int(r['points_T']) - int(r['points_G'])
        assert actual == int(r['diff']) == difference(m, fee, 1) == difference(m, fee, -1)
        counts[m, fee] += 1
    assert counts == {(1, 8): 39, (1, 16): 30, (3, 8): 25, (3, 16): 34}
    save('history', 'm fee n D_plus D_minus',
         [(m, f, n, difference(m, f, 1), difference(m, f, -1))
          for (m, f), n in sorted(counts.items())])
    grid, opposite = [], []
    for m, f in product(range(5), range(17)):
        plus, minus = difference(m, f, 1), difference(m, f, -1)
        if plus * minus < 0:
            opposite.append((m, f))
        use = 'other'
        if (m, f) in counts:
            use = 'training'
        elif m == 2:
            if f in INNER:
                use = 'inner'
            elif f in OUTER:
                use = 'outer'
            elif f == 8:
                use = 'demonstration'
        grid.append((m, f, plus, minus, int(plus * minus < 0), use))
    assert len(grid) == 85 and opposite == [(2, f) for f in range(6, 11)]
    save('grid', 'm fee D_plus D_minus strict_opposition use', grid)


def rule(name, e):
    result = []
    for z, fee in product(SIGNS, FEES):
        if name == 'baseline':
            estimate = 8 - fee
        elif name == 'sign_only':
            estimate = z
        elif name == 'threshold':
            estimate = difference(2, fee, z)
        elif name == 'posterior':
            estimate = 8 - fee + 3 * (1 - 2 * e) * z
        else:
            raise ValueError(name)
        result.append(int(estimate > 0))
    return tuple(result)


def scores(bits, e):
    # For each true world evaluate both possible reads. Accumulate integer
    # weights, then convert to fractions after summing over fees and worlds.
    q, p = e.denominator, e.numerator
    hits, gain, contrast = [0, 0], [0, 0], [0, 0]
    for j, fee in enumerate(FEES):
        side = int(fee in OUTER)
        for true in SIGNS:
            d = difference(2, fee, true)
            assert d != 0
            for read, index in ((-1, j), (1, j + len(FEES))):
                mass = q - p if true == read else p
                choice = bits[index]
                hits[side] += mass * (choice == (d > 0))
                gain[side] += mass * choice * d
                contrast[side] += true * mass * choice
    A, B = F(hits[0], 8*q), F(hits[1], 4*q)
    J = F(contrast[0], 4*q) - F(contrast[1], 2*q)
    return A, B, (A+B)/2, F(gain[0], 8*q), F(gain[1], 4*q), J


def strings(bits):
    encoded = ''.join('GT'[b] for b in bits)
    return encoded[:6], encoded[6:]


def enumerate_maps():
    maps, bounds, policies = [], [], []
    for e in ERRORS:
        tv = 1 - 2*e
        frequencies, extrema = Counter(), defaultdict(set)
        priced, signed = [], []
        results = {}
        for bits in product((0, 1), repeat=12):
            A, B, W, inner_gain, outer_gain, J = scores(bits, e)
            results[bits] = A, B, W, inner_gain, outer_gain
            frequencies[A, B] += 1
            extrema[A, B].add(J)
            minus, plus = strings(bits)
            only_fee = minus == plus
            only_sign = len(set(minus)) == len(set(plus)) == 1
            if only_fee:
                priced.append(W)
                assert A == F(1, 2)
            if only_sign:
                signed.append(W)
                assert B == F(1, 2)
            assert W <= (3 + tv)/4
            maps.append((e, minus, plus, int(only_fee), int(only_sign), A, B, W, inner_gain))
        assert len(results) == 4096 and len(priced) == 64 and len(signed) == 4
        # Cross-check the entire distribution. Eight inner bits are scored
        # against the correct-sign ideal. Outer bits always have fixed optima.
        expected = Counter()
        for k, h in product(range(9), range(5)):
            expected[e + tv*F(k, 8), F(h, 4)] += comb(8, k)*comb(4, h)
        assert frequencies == expected
        for (A, B), values in extrema.items():
            width = 2 * tv * min(B, 1-B)
            assert min(values) == 2*A-1-width and max(values) == 2*A-1+width
        maxA, maxB, maxW, max_inner, max_outer = [max(v) for v in zip(*results.values())]
        nA = sum(x[0] == maxA for x in results.values())
        nB = sum(x[1] == maxB for x in results.values())
        nW = sum(x[2] == maxW for x in results.values())
        joint = sum(x[0] == maxA and x[1] == maxB for x in results.values())
        assert (maxA, maxB, maxW) == (1-e, 1, (3+tv)/4)
        assert nA == (16 if tv else 4096) and nB == 256
        assert joint == nW == (1 if tv else 256)
        assert max(priced) == F(3,4) and max(signed) == F(3,4)-e/2
        # Any externally randomized mixture of fee-only and sign-only rules
        # has an average W no larger than its best deterministic component.
        hull = max(max(priced), max(signed))
        bounds.append((e, tv, len(results), maxA, nA, maxB, nB, maxW, nW, joint,
                       len(priced), max(priced), len(signed), max(signed), hull))
        for name in ('baseline','sign_only','threshold','posterior'):
            bits = rule(name, e)
            A, B, W, net, outer = results[bits]
            if name == 'posterior':
                assert net == max_inner and outer == max_outer
                assert net == sum(max(0, 8-f + 3*tv*z) for f,z in product(INNER, SIGNS))/F(8)
            if name == 'threshold':
                assert W == maxW and net == F(3,2)*tv
            policies.append((e, name, *strings(bits), A, B, W, net))
    save('maps','e z_minus z_plus price_only sign_only A B W return_inner', maps)
    save('bounds', 'e TV maps A_max n_A_max B_max n_B_max W_max n_W_max n_joint '
         'price_maps W_price_max sign_maps W_sign_max W_hull_max', bounds)
    header = 'e rule z_minus z_plus A B W return_inner'
    save('strategies', header, policies)
    save('quarter', header, [r for r in policies if r[0] == F(1,4)])
    print('Verified 128 historical blocks, 85 grid cases and', len(maps), 'map/error pairs.')


if __name__ == '__main__':
    check_history()
    enumerate_maps()
