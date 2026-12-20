"""Recompute the tables in the directory supplied on the command line."""
import csv
import math
import sys
from fractions import Fraction as F
from functools import reduce
from itertools import combinations, product
from pathlib import Path

import numpy as np
from scipy.optimize import differential_evolution

from paths import BASE, BITS, CASES, states

TOL = 1e-12
H = np.array([[1., 1.], [1., -1.]]) / np.sqrt(2)
Z = np.diag([1., -1.])
BELL = np.array([[1.,1.,0.,0.], [0.,0.,1.,1.],
                 [0.,0.,1.,-1.], [1.,-1.,0.,0.]]) / np.sqrt(2)
PAIRS = list(combinations(range(3), 2))


def save(out, name, header, rows):
    with (out / name).open('w', encoding='utf-8', newline='') as fp:
        writer = csv.writer(fp, lineterminator='\n')
        writer.writerow(header.split())
        writer.writerows(rows)


def fmt(value):
    return f'{float(value):.12f}'


def kron(*items):
    return reduce(np.kron, items)


def probabilities(rho, u):
    p = np.diagonal(u.conj().T @ rho @ u, axis1=1, axis2=2).real
    assert p.min() > -TOL and np.max(abs(p.sum(axis=1)-1)) < TOL
    return p


def success(rho, u):
    return probabilities(rho, u).max(axis=0).sum()/3


def local(angles):
    return kron(*(np.array([[1,1],[np.exp(1j*a),-np.exp(1j*a)]])/np.sqrt(2)
                  for a in angles))


def xy_checks(rho, t):
    rows = []
    for word in map(''.join, product('XY', repeat=4)):
        u = local([0 if c == 'X' else np.pi/2 for c in word])
        p = probabilities(rho, u)
        binary = [p[[i,j]].max(axis=0).sum()/2 for i, j in PAIRS]
        rows.append((word, p.max(axis=0).sum()/3, *binary))
    best = np.array([r[1:] for r in rows]).max(axis=0)
    assert abs(rows[0][1] - (1+t)/3) < TOL
    assert abs(best[0] - (1+t)/3) < TOL
    assert np.max(abs(best[1:] - (1+t)/2)) < TOL
    return rows


def primal_dual(rho, t):
    assert np.linalg.eigvalsh(rho).min() >= -TOL
    for i, j in PAIRS:
        distance = np.abs(np.linalg.eigvalsh(rho[i] - rho[j])).sum()/2
        assert abs(distance - t) < TOL
    u = np.eye(16)
    for i in (5,6):
        idx = [i, 15-i]
        u[:,idx] = u[:,idx] @ H
    # Only the differences are diagonal in this basis.
    diff = u.T @ (rho-rho[1]) @ u
    d = np.diagonal(diff, axis1=1, axis2=2)
    assert np.max(abs(diff - d[:, :, None]*np.eye(16))) < TOL
    dual = (rho[1] + u @ np.diag(d.max(axis=0)) @ u.T)/3
    assert np.linalg.eigvalsh(dual-rho/3).min() >= -TOL
    joint = success(rho, u)
    assert abs(joint - np.trace(dual)) < TOL
    assert abs(joint - (1/3+t/2)) < TOL
    return joint, np.trace(dual), np.linalg.eigvalsh(dual-rho/3)[:,0]


def all_cases(out):
    rows = []
    diagnostics = []
    for case, par in enumerate(CASES, 1):
        exact, counts = states(par)
        rho = exact.astype(float)
        t = float(par.distance())
        joint, tr_dual, slacks = primal_dual(rho, t)
        diag = (np.linalg.eigvalsh(rho).min(), *np.trace(rho,axis1=1,axis2=2),
                tr_dual, *slacks)
        diagnostics.append([case, *(fmt(x if abs(x) > 5e-13 else 0) for x in diag)])
        xy = xy_checks(rho, t)
        rows.append((case, *par, *counts, par.distance(), fmt((1+t)/2),
                     fmt(xy[0][1]), fmt(joint)))
        if par == BASE:
            reference = rho
            save(out, 'xy.csv', 'setting ternary KR KY RY',
                 [[word, *map(fmt, scores)] for word, *scores in xy])
    save(out, 'dual.csv',
         'case min_eig trace_K trace_R trace_Y trace_dual slack_K slack_R slack_Y',
         diagnostics)
    save(out, 'cases.csv', 'case s q v a d g paths_K paths_R paths_Y T binary separate joint', rows)
    return reference


def bell_checks(out, rho, t):
    rows = []
    for pair in combinations(range(4), 2):
        order = pair + tuple(i for i in range(4) if i not in pair)
        tensor = kron(BELL,H,H).reshape(2,2,2,2,16)
        u = tensor.transpose(tuple(np.argsort(order)) + (4,)).reshape(16,16)
        p = success(rho,u)
        crosses = pair[0] < 2 <= pair[1]
        assert abs(p - (1/3+t/2 if crosses else (1+t)/3)) < TOL
        rows.append((pair[0]+1, pair[1]+1, int(crosses), fmt(p)))
    save(out, 'bell.csv', 'first second crosses_cut success', rows)


def scan(out, rho, t):
    # Complementary bit strings make every effect depend on one parity.
    # Validate the shortcut against a full Born-rule contraction.
    rng = np.random.default_rng(87)
    deltas = (rho-rho[1])[:,np.arange(16),np.arange(15,-1,-1)]
    best = 0.
    for batch in range(20):
        angles = rng.uniform(0, 2*np.pi, (10000,4))
        phase = np.exp(1j*(angles @ BITS.T))
        signal = (phase[:,::-1].conj()*phase @ deltas.T).real
        scores = (1+np.ptp(signal,axis=1)/2)/3
        if not batch:
            for x, p in zip(angles[:100], scores[:100]):
                assert abs(success(rho,local(x))-p) < TOL
        best = max(best, scores.max())
    opt = differential_evolution(lambda x: -success(rho,local(x)),
                                 [(0,2*np.pi)]*4, tol=1e-13, seed=88)
    assert best <= (1+t)/3 + TOL and abs(-opt.fun-(1+t)/3) < TOL
    save(out, 'equator.csv', 'method seed best_success',
         [('uniform_200000',87,fmt(best)), ('differential_evolution',88,fmt(-opt.fun))])


def noisy_readout(rho, op, eta):
    err = kron(np.eye(2),op,np.eye(2),np.eye(2))
    state = ((1+eta)*rho + (1-eta)*err @ rho @ err.T)/2
    p = probabilities(state,kron(H,BELL,H))
    # Bell column order Phi+, Phi-, Psi+, Psi-. Labels K=0, R=1, Y=2.
    chosen = []
    for x,b,y in product(range(2),range(4),range(2)):
        sign = (-1)**(x+b%2+y)
        chosen.append(1 if sign < 0 else (0 if b < 2 else 2))
    values = p[chosen, np.arange(16)]
    assert np.max(abs(values - p.max(axis=0))) < TOL
    return values.sum()/3


def noise_checks(out, rho, t):
    base, joint = (1+t)/3, F(1,3)+t/2
    rows = []
    for eta in sorted({F(j,100) for j in range(101)} | {F(2,3)}):
        raw, enc = F(1,3)+eta*t/2, base+eta*t/6
        assert enc == (1-eta)*base + eta*joint
        assert abs(noisy_readout(rho, Z, float(eta)) - float(raw)) < TOL
        assert abs(noisy_readout(rho, H @ Z @ H, float(eta)) - float(enc)) < TOL
        rows.append((eta,fmt(base),fmt(raw),fmt(enc),fmt(enc-base)))
    save(out, 'dephasing.csv', 'eta separate direct_Z encoded_Z gain', rows)
    waits = []
    for g in range(101):
        t_g = BASE._replace(g=g).distance()
        eta = F(9,10)**g
        sep = (1+t_g)/3
        waits.append((g,eta,t_g,sep,sep+eta*t_g/6,eta*t_g/6))
    assert max(waits,key=lambda row:row[-1])[0] == 7
    assert all(x[4]<y[4] for x,y in zip(waits,waits[1:]))
    save(out, 'wait.csv', 'g eta T separate encoded_Z gain',
         [[g,*map(fmt,values)] for g,*values in waits])


def optimum_wait(out):
    # Maximise the excess success, not the total success.
    tests = [(F(9,10), F(9,10)), (F(1,2), F(2,3)), (F(1,2), F(9,10)),
             (F(9,10), F(1,2)), (F(9,10), F(19,20)), (F(19,20), F(9,10)),
             (F(4,5), F(49,50)), (F(49,50), F(4,5))]
    rows = []
    for lam, mu in tests:
        x, y = -math.log(lam), -math.log(mu)
        critical = math.log1p(x/y)/x
        lo, hi = math.floor(critical), math.ceil(critical)
        assert 0 <= lo <= hi < 100
        values = [mu**g * (1-lam**g) for g in range(101)]
        best = max(values)
        winners = [g for g,p in enumerate(values) if p == best]
        assert set(winners) <= {lo,hi}
        rows.append((lam, mu, fmt(critical), lo, hi,
                     '|'.join(map(str,winners)), fmt(best)))
    save(out, 'optimum_wait.csv',
         'lambda mu continuous floor ceil best_integer normalized_gain', rows)


def main(out):
    if not __debug__:
        raise RuntimeError('Use Python without optimization to enable checks.')
    out.mkdir(parents=True, exist_ok=True)
    rho = all_cases(out)
    t = BASE.distance()
    assert t == F(12446217,4000000000)
    bell_checks(out,rho,float(t))
    scan(out,rho,float(t))
    noise_checks(out,rho,t)
    optimum_wait(out)
    # Equal sample sizes per arm, two independent proportions.
    from statistics import NormalDist
    normal = NormalDist()
    p0 = float((1+t)/3)
    for eta in (F(1),F(1,2)):
        p1 = float((1+t)/3 + eta*t/6)
        mid = (p0+p1)/2
        n = ((normal.inv_cdf(.975)*math.sqrt(2*mid*(1-mid)) +
              normal.inv_cdf(.80)*math.sqrt(p0*(1-p0)+p1*(1-p1)))/(p1-p0))**2
        n_ceil = math.ceil(n)
        assert n_ceil == {F(1):12996110,F(1,2):51974425}[eta]
        print('Approximate design count per arm (rounded up), eta =',eta,':',n_ceil)
    print('PASS: 8 continuous and discrete waiting-time checks.')
    print('PASS: 12 cases, 36 matrices, 36 binary tests, 12 dual checks.')
    print('PASS: 16 XY settings per case, 6 Bell pairs, 200000 equatorial settings.')
    print('PASS: 102 dephasing settings, 101 waiting times.')
    print('T =',t,'P_sep =',(1+t)/3,'P_joint =',F(1,3)+t/2,'gain =',t/6)


if __name__ == '__main__':
    main(Path(sys.argv[1]))
