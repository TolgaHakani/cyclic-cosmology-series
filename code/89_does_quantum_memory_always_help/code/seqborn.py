"""Born test of X1, a noisy qubit, Bell readout at 3, then fixed X4.

The Bell readout never depends on the final bit. The check uses the complete
16-dimensional input and sums over unobserved Pauli errors before scoring.
Run python3 -B seqborn.py OUTPUT_DIRECTORY alongside born89.py and paths.py.
"""
import csv
from math import sqrt
from pathlib import Path
import sys

import numpy as np
from born89 import H, I, X, Z, U, K, R, Y, check, classical, fmt, score
from paths import ALT, BASE, MODELS, matrix

# Rows are the Bell bras Phi+, Phi-, Psi+, Psi- after the local rotations.
BELL = np.array([[1, 0, 0, 1], [1, 0, 0, -1],
                 [0, 1, 1, 0], [0, 1, -1, 0]]) / sqrt(2)
# At X4 = -1 the missing Y correction swaps Phi+ <-> Psi-, Phi- <-> Psi+.
DECISION = ((K, Y, K, R), (R, K, Y, K))


def effects(p):
    errors = (I, X, 1j*X@Z, Z)
    weights = [(1+3*p)/4] + [(1-p)/4]*3
    for bit, a in enumerate((1, -1)):
        left = U @ np.diag([1, a]) @ X @ np.kron(H[bit], I)
        # Read 2 and 3 jointly. Past this point only classical outcomes remain.
        bras = [BELL @ np.kron(error @ left, U) for error in errors]
        for j in range(4):
            E123 = sum(w*np.outer(M[j].conj(), M[j]) for w, M in zip(weights, bras))
            for final, x4 in enumerate(H):
                yield np.kron(E123, np.outer(x4, x4)), DECISION[final][j]


def main(out):
    out.mkdir(exist_ok=True, parents=True)
    ps = [0., 1/3, 2/5, 1/2, 0.6, 0.658672, 0.66346, 0.6634677260732097,
          0.66347, 2/3, 1/sqrt(2), 0.8, 1.]
    with (out / 'seqborn.csv').open('w', newline='', encoding='utf-8') as fp:
        w = csv.writer(fp, lineterminator='\n')
        w.writerow('source p T P_classic P_Bell_before_X4 P_formula P_best_tested gain_tested'.split())
        for name, par in [('base', BASE), ('alt', ALT), ('zero_gap', BASE._replace(g=0))]:
            rho = np.array([matrix(par, m)[0] for m in MODELS], dtype=float)
            T = float(par.distance())
            pc = score(rho, classical())
            check(pc, (1+T)/3)
            for p in ps:
                bell = score(rho, effects(p))
                target = 1/3 + p*T/2
                check(bell, target)
                best = max(pc, bell)
                check(best, 1/3 + T*max(1., 1.5*p)/3)
                w.writerow([name, *map(fmt, (p, T, pc, bell, target, best, best-pc))])


if __name__ == '__main__':
    main(Path(sys.argv[1]))
