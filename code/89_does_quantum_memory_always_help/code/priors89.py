"""Unequal priors, H88 reference source. Certified bounds by rational arithmetic.

Run python3 -B code/priors89.py results with paths.py in code/.
The 2-dimensional-message value is bracketed, not assumed optimal.
"""
import csv
from fractions import Fraction as F
from pathlib import Path
import sys
from paths import BASE, states

MARGIN = F(36, 1000)  # certified lower spectral bound on rho_Y
TAU = BASE.distance() / 2
CASES = [F(2433, 2500), F(394, 403), F(99, 100), F(1)]


def need(ok):
    if not ok:
        raise ArithmeticError('prior certificate failed')


def ldl(A):
    """Exact positive definiteness check by successive Schur complements."""
    while A:
        if A[0][0] <= 0:
            return False
        A = [[row[j] - row[0]*A[0][j]/A[0][0] for j in range(1, len(A))]
             for row in A[1:]]
    return True


def source():
    Y = states(BASE)[0][2]
    need(ldl([[Y[i,j] - (i == j)*MARGIN for j in range(16)]
              for i in range(16)]))
    # Columns of the even weight-two sector are proportional to e_i+e_(15-i).
    indices = (5,6,3)
    M = [[Y[i,j]+Y[i,15-j] for j in indices] for i in indices]
    for i in range(16):
        for j in indices:
            need(Y[i,j]+Y[i,15-j] == (Y[15-i,j]+Y[15-i,15-j]
                 if min(i,15-i) in indices else 0))
    return M


def root(M, delta, n):
    """Bracket the positive part of the top eigenvalue of W_n-delta M_n."""
    def above(x):
        return ldl([[delta*M[i][j] + (i == j)*(x - (TAU,-TAU,0)[i])
                    for j in range(n)] for i in range(n)])
    if above(0):
        return F(0), F(0)
    lo, hi = F(0), 2*TAU
    need(above(hi))
    for _ in range(80):
        mid = (lo+hi)/2
        if above(mid):
            hi = mid
        else:
            lo = mid
    return lo, hi


def tail(M, delta, lo, hi):
    """Lower bound sigma_4^2 and half of the tail past Schmidt rank 2."""
    # For u proportional to (1,b,c), solve the bottom two rows at x=lambda.
    a, b0, c0 = M[0]
    _, d, e = M[1]
    _, _, f = M[2]
    def entries(x):
        return TAU+delta*d+x, delta*f+x
    def denom(x):
        u,v = entries(x)
        return u*v-(delta*e)**2
    need(denom(lo)>0 and lo>0)
    def numer(x):
        u,v = entries(x)
        return (delta*(delta*e*c0-b0*v), delta*(delta*e*b0-c0*u))
    # Numerators decrease and the denominator increases with x.
    bounds = [sorted(i/j for i in pair for j in (denom(lo),denom(hi)))
              for pair in zip(numer(lo),numer(hi))]
    B,C = [max(map(abs,row)) for row in bounds]
    if delta:
        need(B<1 and bounds[1][-1]<0 and C<1-B)
    # Singular values proportional to 1+b,1-b,|c|,|c|.
    return bounds[1][-1]**2/(2*(1+B*B+C*C))


def fmt(x):
    n = round(x*10**12)
    return f'{n//10**12}.{n%10**12:012d}'


def main(out):
    out.mkdir(parents=True,exist_ok=True)
    M = source()
    with (out/'priors.csv').open('w',encoding='ascii',newline='') as fp:
        wr = csv.writer(fp,lineterminator='\n')
        wr.writerow('nu pi_K pi_R pi_Y lambda sigma4sq_lb P_classic P2_lb P2_ub P3_ub P_joint'.split())
        for nu in CASES:
            pi = 1/(2+nu)
            delta = 1-nu
            classic = pi*(1+2*TAU)
            lo,hi = root(M,delta,3)
            need(fmt(lo)==fmt(hi) and fmt(classic+pi*lo)==fmt(classic+pi*hi))
            w = tail(M,delta,lo,hi)
            # Round tail DOWN before using it in either upper bound.
            w = F((w*10**12)//1,10**12)
            lower = classic+pi*root(M,delta,2)[0]
            def upper(weight):
                return classic+pi*max(0,hi-delta*MARGIN*weight/(1-weight))
            need(classic<=lower<=upper(2*w)<=upper(w))
            if delta:
                need(upper(w)<classic+pi*lo)
            if nu==CASES[0]:
                need(upper(w)==classic and w>F(12,1000))
            else:
                need(lower>classic)
            # Display lower/upper bounds with directed decimal rounding.
            down = lambda x: fmt(F((x*10**12)//1,10**12))
            up = lambda x: fmt(-F(((-x)*10**12)//1,10**12))
            wr.writerow([nu,pi,pi,nu*pi,fmt(lo),down(w),fmt(classic),
                         down(lower),up(upper(2*w)),up(upper(w)),fmt(classic+pi*lo)])


if __name__=='__main__':
    main(Path(sys.argv[1]))
