"""Exact discrimination bounds for accessible outcomes (+, -, ?).

The TV distance t below is always computed on recorded outcomes.
Two distinct axes retain their labels on a no-refresh path. Opposite
directions on one unoriented axis give the same recorded label instead.
The output pair, not any hidden state, is passed to the bounds check.
"""
import csv
from fractions import Fraction as F
from itertools import product
from pathlib import Path

OUT = Path(__file__).resolve().parents[1] / 'results'


def check_outputs(p, q, common):
    """Verify every deterministic readout and one independent fair tie-break."""
    assert sum(p) == sum(q) == 1
    assert all(0 <= b <= min(x,y) for b,x,y in zip(common,p,q))
    t = sum(abs(x-y) for x,y in zip(p,q)) / 2
    h = sum(common)
    overlap = sum(min(x,y) for x,y in zip(p,q))
    assert 0 <= h <= overlap <= 1 and t <= 1-h and t == 1-overlap

    def accuracy(guess_plus):
        return sum(g*x + (1-g)*y for g,x,y in zip(guess_plus,p,q)) / 2

    # Every randomized rule is a convex combination of these eight maps.
    values = [accuracy(g) for g in product((0,1), repeat=3)]
    assert len(values) == 8 and all(2*a-1 <= t for a in values)
    assert 2*max(values)-1 == t
    a = accuracy((1,0,F(1,2)))
    assert 2*a-1 <= t
    return a, 2*a-1, t, h, 1-h, overlap, 1-overlap, max(values)


def run():
    rows = []
    for r,n,w in product((F(0),F(4,5),F(1)), (1,4,8,32), (F(0),F(1,8),F(1,2))):
        reset = (w,w,1-2*w)
        common = tuple((1-r**n)*x for x in reset)

        def evolve(label):
            law = tuple(F(i == label) for i in range(3))
            for _ in range(n):
                law = tuple(r*x+(1-r)*b for x,b in zip(law,reset))
            return law

        for case,minus_label in [('distinct_axes',1),('opposite_directions_same_axis',0)]:
            p,q = evolve(0),evolve(minus_label)
            bounds = check_outputs(p,q,common)
            assert bounds[2] == (r**n if minus_label else 0)
            rows.append([case,r,n,w,*p,*q,*bounds])

    OUT.mkdir(exist_ok=True)
    with (OUT/'witness.csv').open('w',newline='',encoding='utf-8') as f:
        writer = csv.writer(f,lineterminator='\n')
        writer.writerow(('case r n q p_plus p_minus p_unknown m_plus m_minus m_unknown '
                         'a lower t_observed h_refresh upper_refresh h_overlap upper_overlap a_best').split())
        writer.writerows(rows)
    print(len(rows), 'output pairs,', 8*len(rows), 'deterministic readout checks, all exact.')


if __name__ == '__main__':
    run()
