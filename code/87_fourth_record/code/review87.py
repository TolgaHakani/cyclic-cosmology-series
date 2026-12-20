"""Additional exact checks. Run from the package root with python3 -B code/review87.py."""
from collections import defaultdict
from fractions import Fraction as F
from itertools import combinations, product
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
import trace87 as tr


def clock_readings(t):
    # Use minutes after midnight on the independent reference.
    a = t - 60 * (t >= 420)
    b = 360 + F(t - 360, 2)
    c = 360 + F(min(t, 480) - 360, 2) + max(t - 480, 0)
    return a, b, c


def clocks():
    checks = {360: (360, 360, 360), 450: (390, 405, 405),
              480: (420, 420, 420), 540: (480, 450, 480)}
    for minute, row in checks.items():
        assert clock_readings(minute) == row
    # Half speed only until 07:00 gives 07:30 at 08:00, missing the second photo.
    assert 360 + (420 - 360) // 2 + 480 - 420 == 450
    print("Dial readings A / B / C, in minutes after midnight", checks)


def programmed(s, q, v, d):
    # In the wait we apply one fixed phase displacement and draw a fresh
    # speed on every trial. There is no other update during the wait.
    # A displacement at the start of the second outer interval cancels
    # exactly from its phase difference. A reset inside either interval
    # introduces an independent uniform phase. Its nonzero Fourier index
    # averages to zero. Enumerate both outer renewal histories explicitly.
    pe = F(0)
    total = [F(0), F(0)]
    for flags in product((0, 1), repeat=2*d):
        n = sum(flags)
        weight = s**(2*d-n)*(1-s)**n
        if not n:
            pe += weight
        for j, sign in enumerate((-1, 1)):
            # Compute E[exp(i*(delta1 + sign*delta2))] by phase labels.
            label = 0
            indices = defaultdict(int)
            exponents = []
            for k, coeff in enumerate((1, sign)):
                age = 0
                indices[label] -= coeff
                for reset in flags[k*d:(k+1)*d]:
                    if reset:
                        label += 1
                        age = 0
                    else:
                        age += 1
                indices[label] += coeff
                exponents.append(coeff*age)
            if not any(indices.values()):
                total[j] += weight*q**sum(map(abs, exponents))
    assert pe == s**(2*d) > 0
    D, B = v**4*(total[0]-total[1])/4, v**4*sum(total)/4
    assert D == 0 and B/pe == v**4*q**(2*d)/2 and B == v**4*(s*q)**(2*d)/2
    return pe, B/pe, B


def phase_moment(marks, times, mode, s, q, a):
    # Pull each Fourier coefficient backward from the last preparation,
    # tracking integer powers (m,n) of the phase and velocity respectively.
    poly = {(0, 0): F(1)}
    pr = a if mode == "redraw" else F(0)
    pf = a/2 if mode == "flip" else F(0)
    for step in range(times[-1], -1, -1):
        exponent = sum(mark for mark, t in zip(marks, times) if t == step)
        terms = defaultdict(F)
        for (m,n), mass in poly.items():
            m += exponent
            if step == 0:
                terms[m,n] += mass
                continue
            terms[m,n+m] += s*mass
            if not m:
                terms[0,n] += (1-s)*(1-pr-pf)*mass
                terms[0,-n] += (1-s)*pf*mass
                terms[0,0] += (1-s)*pr*mass*q**abs(n)
        poly = terms
    return sum(z*q**abs(n) for (m,n),z in poly.items() if m == 0)


def test_point(s,q,v,a,d,g):
    times = (0,d,d+g,2*d+g)
    states, contrasts = {}, {}
    for m in tr.TYPES:
        moments = {k:phase_moment(k,times,m,s,q,a) for k in tr.BAL}
        rho = tr.state(moments,v)
        states[m] = rho
        xx,xy,uu,vv = (tr.pauli_trace(rho,w) for w in tr.WORDS)
        contrasts[m] = (xx-xy,uu+vv)
    for l,r in combinations(tr.TYPES,2):
        dist, _ = tr.trace_distance(states[l],states[r])
        dD, dB = (abs(u-w) for u,w in zip(contrasts[l],contrasts[r]))
        assert dist == max(dD,dB)/4
        assert dist == v**4*(s**(2*d)-(s*q)**(2*d))*(1-(1-a*(1-s))**g)/16
        assert dist == (F(12446217,4000000000) if g==3 else F(0))
        print("gap",g,l,r,"distance",dist,"best",("D" if dD>dB else "B" if dB>dD else "tie"))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O to enable exact checks.")
    clocks()
    for parms in product((F(1,2),F(4,5),F(1)),(F(1,3),F(3,4),F(1)),
                         (F(1,2),F(9,10),F(1)),(1,2,3)):
        if parms[0]*parms[1] < 1:
            programmed(*parms)
    print("P(E), B_E, B", programmed(F(4,5),F(3,4),F(9,10),2))
    for g in (0,3):
        test_point(F(4,5),F(3,4),F(9,10),F(1,2),2,g)
