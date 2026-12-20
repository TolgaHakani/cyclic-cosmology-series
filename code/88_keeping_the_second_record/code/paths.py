"""Exact forward path sum for four preparations at times 0,d,d+g,2d+g."""
from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import lcm
from typing import NamedTuple

import numpy as np


class Parameters(NamedTuple):
    s: F
    q: F
    v: F
    a: F
    d: int
    g: int

    def distance(self):
        s, q, v, a, d, g = self
        return v**4 * s**(2*d) * (1-q**(2*d)) * (1-(1-a*(1-s))**g) / 16


BASE = Parameters(F(4,5), F(3,4), F(9,10), F(1,2), 2, 3)
ALT = Parameters(F(2,3), F(1,3), F(3,5), F(2,5), 1, 2)
CASES = [BASE, ALT, ALT._replace(g=1), ALT._replace(a=F(1)),
         BASE._replace(v=F(1)), BASE._replace(d=1, g=5),
         BASE._replace(s=F(9,10), q=F(4,5), d=3, g=1),
         ALT._replace(v=F(1,2), d=2, g=2),
         BASE._replace(g=0), ALT._replace(a=F(0)),
         ALT._replace(s=F(1)), ALT._replace(q=F(1))]
BITS = np.array(list(product(range(2), repeat=4)))
DIFF = BITS[:, None, :] - BITS[None, :, :]
MODELS = ('K', 'R', 'Y')


def paths(par, model):
    """Record each observation as (phase index, speed index, signed age).

    Each independent uniform phase has a new index. Signed age counts steps
    since the most recent phase renewal in units of the active speed draw.
    """
    s, q, v, a, d, g = par
    # A: advance. H: reset phase only. R: redraw speed. F: reverse speed.
    change = {'K': F(0), 'R': a, 'Y': a/2}[model]
    probs = {'A': s, 'H': (1-s)*(1-change),
             ('F' if model == 'Y' else 'R'): (1-s)*change}
    unit = lcm(*(p.denominator for p in probs.values()))
    weights = {k: int(unit*p) for k, p in probs.items() if p}
    times = (0, d, d+g, 2*d+g)
    histories = Counter()
    for seq in product(weights, repeat=times[-1]):
        phase = speed = age = 0
        direction = weight = 1
        observations = [(0, 0, 0)]
        for step, event in enumerate(seq, 1):
            weight *= weights[event]
            if event == 'A':
                age += direction
            else:
                phase += 1
                age = 0
                if event == 'F':
                    direction *= -1
                elif event == 'R':
                    speed += 1
            # At g=0 the two middle preparations use the very same phase.
            observations.extend([(phase, speed, age)] * times.count(step))
        histories[tuple(observations)] += weight
    denominator = unit**times[-1]
    assert sum(histories.values()) == denominator
    return histories, denominator, len(weights)**times[-1]


def matrix(par, model):
    histories, denom, count = paths(par, model)
    moments = {}
    for signs in product((-1, 0, 1), repeat=4):
        # Uniform offsets must cancel separately, so total imbalance vanishes.
        if sum(signs):
            continue
        weights = Counter()
        for history, mass in histories.items():
            phases, speeds = Counter(), Counter()
            for (phase, speed, age), sign in zip(history, signs):
                phases[phase] += sign
                speeds[speed] += age*sign
            if not any(phases.values()):
                weights[sum(map(abs, speeds.values()))] += mass
        moment = sum((par.q**i * m for i, m in weights.items()), F(0)) / denom
        moments[signs] = par.v**sum(map(abs, signs))*moment/16
    state = np.array([[moments.get(tuple(row), F(0)) for row in sub]
                      for sub in DIFF], dtype=object)
    assert (state == state.T).all() and np.trace(state) == 1
    return state, count


def states(par):
    records = [matrix(par, model) for model in MODELS]
    matrices, counts = zip(*records)
    rho = np.array(matrices, dtype=object)
    t = par.distance()
    for delta, (u, w) in zip(rho-rho[1], ((0,t), (0,0), (t/2,t/2))):
        expected = np.full((16,16), F(0), dtype=object)
        expected[5,10] = expected[10,5] = u
        expected[6,9] = expected[9,6] = w
        assert (delta == expected).all()
    return rho, counts
