"""Rebuild full four-qubit states and test the protocols by the Born rule.

Run python3 -B born89.py OUTPUT_DIRECTORY with Paper 88's paths.py alongside.
The noisy protocol uses no discarded outcome. The probability column called
P_best_tested takes the better of the weak scheme and the classical fallback;
it makes no claim of global optimality.
"""
import csv
from itertools import product
from math import sqrt
from pathlib import Path
import sys

import numpy as np
from paths import BASE, ALT, MODELS, matrix

TOL = 1e-12
I = np.eye(2)
X = I[::-1]
Z = np.diag([1., -1.])
H = np.array([[1., 1.], [1., -1.]]) / sqrt(2)
U = np.diag([1., 1j]) @ H       # X -> Z, Y -> X
ODD = np.eye(4)[[1, 2]]        # |01>, |10> -> |0>, |1>
K, R, Y = (MODELS.index(j) for j in ('K', 'R', 'Y'))


def check(value, reference):
    error = np.max(np.abs(value - reference))
    if not error < TOL:
        raise ArithmeticError(f'Born check failed: {error}')


def score(rho, outcomes):
    """Each item is an input effect and a fixed decision, not a fitted label."""
    effects, labels = zip(*outcomes)
    E = np.array(effects)
    check(E, E.conj().transpose(0, 2, 1))
    check(E.sum(axis=0), np.eye(16))
    check(min(0., np.linalg.eigvalsh(E).min()), 0.)
    probs = np.einsum('mij,bji->mb', rho, E)
    check(probs.imag, 0.)
    check(min(0., probs.real.min()), 0.)
    check(probs.sum(axis=1), 1.)
    hits = probs.real[list(labels), np.arange(len(labels))]
    check(hits, probs.real.max(axis=0))
    return hits.sum() / len(MODELS)


def classical():
    for signs in product([1, -1], repeat=4):
        v = np.array([1.])
        for a in signs:
            v = np.kron(v, np.array([1., a]) / sqrt(2))
        yield np.outer(v, v), K if np.prod(signs) == 1 else R


def slices(outer):
    if not outer:
        yield ODD, ODD
        return
    # Measure X_1, X_4. Correct the retained qubits 2 and 3 locally.
    # Each map acts as ODD/sqrt(2) on the corresponding signal sector.
    for a, b in product([1, -1], repeat=2):
        left = np.diag([1, a]) @ X @ np.kron([1, a], I) / sqrt(2)
        right = np.diag([b, 1]) @ np.kron(I, [1, b]) / sqrt(2)
        check(left @ ODD.T, I / sqrt(2))
        check(right @ ODD.T, I / sqrt(2))
        yield left, right


def decisions(p, r):
    """Output measurement after the channel, ordered as memory then receiver."""
    t = p * sqrt(1 - r*r)
    s = sqrt(r*r + t*t)
    # Odd block of the K-R contrast is proportional to -p I - r Z + t X.
    positive = (I + (t*X - r*Z)/s) / 2 if s else I / 2
    even = np.eye(4)[[0, 3]]
    return [(even.T @ ((I + X)/2) @ even, K),
            (even.T @ ((I - X)/2) @ even, Y),
            (ODD.T @ positive @ ODD, K),
            (ODD.T @ (I-positive) @ ODD, R)]


def effects(p, r, outer):
    if not outer:
        # Both blocks test odd parity. If either fails, always guess R.
        project = np.kron(ODD, ODD)
        yield np.eye(16) - project.T @ project, R
    F = np.diag(np.sqrt([(1+r)/2, (1-r)/2]))
    # Kraus operators F and FX have effects (I +/- r Z)/2.
    check(F @ F + X @ F @ F @ X, I)
    pulled = []
    for E, label in decisions(p, r):
        # Heisenberg adjoint D_p* on the transmitted system only.
        partial = np.trace(E.reshape(2, 2, 2, 2), axis1=0, axis2=2)
        pulled.append((p*E + (1-p)*np.kron(I/2, partial), label))
    for left, right in slices(outer):
        for correction in (I, X):
            # The branch bit selects the receiver's correction.
            A = np.kron(F @ correction @ U @ left, correction @ U @ right)
            for E, label in pulled:
                yield A.conj().T @ E @ A, label


def fmt(v):
    return f'{0. if abs(v) < 5e-13 else v:.12f}'


def main(out):
    out.mkdir(exist_ok=True, parents=True)
    root = 0.6634677260732097
    ps = [0., 1/3, 2/5, 1/2, 0.6, 0.658672, 0.66346, root,
          0.66347, 2/3, 1/sqrt(2), 0.8, 1.]
    with (out / 'born.csv').open('w', newline='', encoding='utf-8') as fp:
        w = csv.writer(fp, lineterminator='\n')
        w.writerow('source p r T P_classic P_Bell P_block P_X14 P_formula P_best_tested gain_tested'.split())
        for name, par in [('base', BASE), ('alt', ALT), ('zero_gap', BASE._replace(g=0))]:
            # Generate each state from the source law without inserting differences.
            rho = np.array([matrix(par, m)[0] for m in MODELS], dtype=float)
            check(np.trace(rho, axis1=1, axis2=2), 1.)
            check(min(0., np.linalg.eigvalsh(rho).min()), 0.)
            T = float(par.distance())
            C = np.kron(np.kron(X, X), np.kron(X, X))
            check(np.trace(C @ (rho[K]-rho[R])), 2*T)
            pc = score(rho, classical())
            check(pc, (1+T)/3)
            for p in ps:
                r = sqrt((1-2*p*p)/(1-p*p)) if p < 1/sqrt(2) else 0.
                bell = score(rho, effects(p, 0., False))
                check(bell, 1/3 + p*T/2)
                block = score(rho, effects(p, r, False))
                early = score(rho, effects(p, r, True))
                t = p * sqrt(1-r*r)
                target = 1/3 + T*(p + t + sqrt(r*r + t*t))/6
                check(block, target)
                check(early, target)
                if p == root:
                    check(block, pc)
                best = max(pc, block)
                w.writerow([name, *map(fmt, (p, r, T, pc, bell, block, early, target, best, best-pc))])


if __name__ == '__main__':
    main(Path(sys.argv[1]))
