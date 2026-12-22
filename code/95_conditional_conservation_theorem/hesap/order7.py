"""Makale 95 / Paper 95. Seventh-order counter-check of the sixth-order truncation.

Applies the phase-band criterion of expanded95.py to every net index with
||r||_1 = 7 and tests, in exact integer arithmetic, whether the union with the
orders <= 6 still admits a common positive weight w (A w = 0, w > 0).
Absence is certified by an integer c with c^T A >= 0 and c^T A != 0.
Absence of w is not a proof of growth. Orders >= 8 are not scanned.
"""
from pathlib import Path
from fractions import Fraction
from math import lcm
import csv
import numpy as np
from scipy.optimize import linprog

here = Path(__file__).resolve().parent
z = np.load(here/'H95_Grup_Denetimi/test95/angles14.npz')
theta, sig, T, alpha = z['phase'], z['sig'].astype(int), float(z['T']), z['alpha']
M = 13


def first_positive(R):
    return R[R[np.arange(len(R)), (R != 0).argmax(1)] > 0].astype(int)


# dimension 0 holds only the empty index of order 0
def indices(nmax):
    V = {0: np.zeros((1, 0), np.int8)}
    for _ in range(M):
        N = {}
        for n in range(nmax+1):
            parts = [np.c_[V[n-abs(c)], np.full(len(V[n-abs(c)]), c, np.int8)]
                     for c in range(-n, n+1) if n-abs(c) in V]
            if parts:
                N[n] = np.vstack(parts)
        V = N
    return {n: first_positive(V[n]) for n in range(1, nmax+1)}


def active(R, s, eta):
    d, B = R@theta, R@alpha*T
    lo, hi = d+s*np.minimum(0, B.min(1)), d+s*np.maximum(0, B.max(1))
    return np.ceil((lo-eta)/(2*np.pi)) <= np.floor((hi+eta)/(2*np.pi))


def integer(x, limit):
    q = [Fraction(float(v)).limit_denominator(limit) for v in x]
    k = lcm(*(v.denominator for v in q))
    return [int(v*k) for v in q]


def times(c, A):
    return [sum(int(a)*int(b) for a, b in zip(c, col)) for col in zip(*A.tolist())]


def positive_weight(A):
    n = len(A)
    r = linprog(np.r_[np.zeros(M), 1], A_eq=np.c_[A, np.zeros(n)], b_eq=np.zeros(n),
                A_ub=np.c_[np.eye(M), -np.ones(M)], b_ub=np.zeros(M),
                bounds=[(1, None)]*(M+1), method='highs')
    if r.status:
        return None
    w = integer(r.x[:-1], 100000)
    assert min(w) > 0 and all(sum(int(a)*b for a, b in zip(row, w)) == 0 for row in A)
    return w


def obstruction(A):
    """Vertex LP solution, made rational and verified exactly."""
    n = len(A)
    r = linprog(np.ones(2*n), A_ub=-np.c_[A.T, -A.T], b_ub=np.zeros(M),
                A_eq=[np.r_[A.sum(1), -A.sum(1)]], b_eq=[1], method='highs-ds')
    if r.status:
        return None
    for limit in (100, 1000, 10000, 100000, 1000000):
        c = integer(r.x[:n]-r.x[n:], limit)
        v = times(c, A)
        if min(v) >= 0 and max(v) > 0:
            return c, v
    raise ArithmeticError('no exact certificate')


if __name__ == '__main__':
    V = indices(7)
    low, high = np.vstack([V[n] for n in range(1, 7)]), V[7]
    print('net indices: orders 1-6', len(low), ' order 7', len(high))
    for s in (1e-11, 1e-10, 1e-9):
        for eta in (1e-6, 1e-5):
            a, b = low[active(low, s, eta)], high[active(high, s, eta)]
            R = np.vstack([a, b]); A = R*sig
            w = positive_weight(A)
            print(f's={s:g} eta={eta:g}: active {len(a)} + {len(b)}, rank {np.linalg.matrix_rank(A)}')
            if w:
                print('   positive weight', w, 'ratio', Fraction(max(w), min(w)))
            else:
                c, v = obstruction(A)
                print('   no positive weight; integer c =', c)
                print('   c^T A =', v)
            with open(here/f'order7_s{s:.0e}_eta{eta:.0e}.csv', 'w', newline='') as f:
                q = csv.writer(f)
                q.writerow(['order', 'phase', *['A'+str(i) for i in range(M)]])
                q.writerows([int(abs(r).sum()), repr(float(r@theta)), *(r*sig)] for r in R)
