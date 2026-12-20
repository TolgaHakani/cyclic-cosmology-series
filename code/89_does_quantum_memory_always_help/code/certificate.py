"""Paper 89. One-sided certificate at the algebraic threshold.
Standard library only. No floating point or external SDP solver is used.
Pass the output directory as the sole argument.
"""
import csv
from fractions import Fraction as F
from itertools import permutations
from math import isqrt, prod
from pathlib import Path
import sys

if not __debug__:
    raise RuntimeError('Run Python without -O or -OO.')
S = 10**12
N = 1024
LOW, HIGH = 663467726073, 663467726074
PB = F(83, 125)  # 0.664, a rational majorant
HERE = Path(__file__).resolve().parent

def need(ok, why):
    if not ok:
        raise ArithmeticError(why)

def up(x, den):
    return -((-x) // den)

class Box:
    """Closed interval [lo/S,hi/S]. Integer floor, ceiling and square root."""
    __slots__ = ('lo', 'hi')
    def __init__(self, lo, hi):
        need(isinstance(lo,int) and isinstance(hi,int) and lo<=hi, 'invalid interval')
        self.lo, self.hi = lo, hi
    @staticmethod
    def exact(n):
        return n if isinstance(n,Box) else Box(n*S,n*S)
    def __neg__(self):
        return Box(-self.hi,-self.lo)
    def __add__(self,z):
        z = Box.exact(z)
        return Box(self.lo+z.lo,self.hi+z.hi)
    __radd__ = __add__
    def __sub__(self,z):
        return self + (-z)
    def __rsub__(self,z):
        return -self + z
    def __mul__(self,z):
        z = Box.exact(z)
        t = [a*b for a in (self.lo,self.hi) for b in (z.lo,z.hi)]
        return Box(min(t)//S,up(max(t),S))
    __rmul__ = __mul__
    def __truediv__(self,z):
        z = Box.exact(z)
        need(z.lo>0,'division by an interval meeting zero')
        return self * Box(S*S//z.hi,up(S*S,z.lo))
    def sqrt(self):
        need(self.lo>=0,'unverified square root')
        return Box(isqrt(self.lo*S),isqrt(self.hi*S)+1)

def add(a,b):
    return [[x+y for x,y in zip(ra,rb)] for ra,rb in zip(a,b)]
def sub(a,b):
    return [[x-y for x,y in zip(ra,rb)] for ra,rb in zip(a,b)]
def twice(a):
    return add(a,a)
def join(a,b,c):
    return [u+v for u,v in zip(a,b)]+[u+v for u,v in zip(b,c)]
def matrix(f,a,b):
    return [[f+b,a],[a,f-b]]

def inequalities(p,r,t,V1,V2,D):
    Q, P = matrix(p,r,t), matrix(p,r,-t)
    L = add(sub(V2,V1),D)
    A0, B0 = sub(V1,P), add(V2,P)
    return [sub(V2,Q), add(V2,Q), join(sub(V1,Q),D,add(V1,Q)),
            A0, sub(twice(B0),L), join(add(twice(A0),L),L,twice(B0))]

def pivots(W):
    """Interval Schur complements in the displayed row order."""
    out = []
    while W:
        u = W[0][0]
        need(u.lo>0, 'a pivot could not be shown positive')
        out.append(u.lo)
        W = [[W[i][j] - W[i][0]*W[0][j]/u for j in range(1,len(W))]
             for i in range(1,len(W))]
    return out

def first_region(out):
    p = Box(LOW,HIGH)
    minima = [10*S]*6
    prev = 0
    with (out/'intervals.csv').open('w',encoding='utf-8',newline='') as f:
        wr=csv.writer(f,lineterminator='\n')
        wr.writerow(['i','r_lo_scaled','r_hi_scaled','H1','H2','J1','J2','J3','J4'])
        for i in range(N):
            r=Box((3*i*S)//(4*N),up(3*(i+1)*S,4*N))
            need(r.lo<=prev<=r.hi,'gap')
            prev = r.hi
            t = p*(1-r*r).sqrt()
            s = (r*r+t*t).sqrt()
            e = 2-p-t-s
            # e >= 0 follows by Cauchy-Schwarz in the paper. It can vanish.
            g = p+e-r*r/(p+t)
            need(g.lo>0 and (t+e).lo>0,'Schur factor')
            k = 2*((t+e)*g).sqrt()
            V1 = [[p+t,r],[r,p+t+2*e]]
            V2 = [[s+p*t/s,p*r/s],[p*r/s,s-p*t/s]]
            D = [[0,0],[0,k]]
            # First four LMIs are proved analytically, including singular faces.
            H,J=inequalities(p,r,t,V1,V2,D)[-2:]
            lower = pivots(H)+pivots(J)
            wr.writerow([i,r.lo,r.hi]+lower)
            minima = [min(a,b) for a,b in zip(minima,lower)]
    need(prev*4==3*S, 'right endpoint')
    return minima

def det(M):
    n = len(M)
    def term(pi):
        inv=sum(pi[i]>pi[j] for i in range(n) for j in range(i+1,n))
        return (-1)**inv * prod(M[i][pi[i]] for i in range(n))
    return sum(term(pi) for pi in permutations(range(n)))

def middle_region(out):
    rows=[]
    with (HERE/'vertices.csv').open(encoding='ascii') as fp:
        rd=csv.reader(fp)
        need(next(rd)==list('rtfabcdk'),'header')
        for row in rd: rows.append(list(map(F,row)))
    need([row[0] for row in rows]==list(map(F,['.75','.8','.85','.89'])),'vertices')
    minors, slack = [],[]
    with (out/'minors.csv').open('w',encoding='ascii',newline='') as f:
        wr=csv.writer(f,lineterminator='\n')
        wr.writerow(['r','matrix','order','leading_minor'])
        for r,t,u,a,b,c,d,k in rows:
            need(t>0,'nonpositive vertex')
            Vs = matrix(u,a,b),matrix(2-u,c,d),[[0,0],[0,k]]
            for name,W in zip(['V2-Q','V2+Q','block','A0','H','J'],
                              inequalities(PB,r,t,*Vs)):
                for j in range(1,len(W)+1):
                    v=det([row[:j] for row in W[:j]])
                    need(v>0,'vertex not certified')
                    minors.append(v)
                    wr.writerow([r,name,j,v])
    for a,b in zip(rows,rows[1:]):
        m = (b[1]-a[1])/(b[0]-a[0])
        h = a[1]-m*a[0]
        # h+m r >= PB sqrt(1-r^2) by Cauchy-Schwarz if h^2 >= m^2+PB^2.
        slack.append(h*h-m*m-PB*PB)
        need(h>0 and slack[-1]>0,'chord below curve')
    return minors,slack

def main(out):
    out.mkdir(parents=True,exist_ok=True)
    def polynomial(p):
        return (2-p)**2*(1-p*p)-1
    need(F(1,2)<F(LOW,S)<F(HIGH,S)<PB<F(2,3),'root range')
    need(polynomial(F(LOW,S))>0>polynomial(F(HIGH,S)), 'root isolation')
    low=first_region(out)
    minors,slack=middle_region(out)
    edge=F(89,100)**2*(1-PB**2)-PB**2
    need(edge>0,'last region')
    print('PASS. Exact arithmetic only.')
    print('Root bracket (open):',F(LOW,S),F(HIGH,S))
    print('Scale:', S, 'cells:',N,'pivots:',6*N)
    print('Scaled pivot lower bounds:',*low)
    print('Smallest scaled pivot lower bound:',min(low))
    print('Positive leading minors:',len(minors),'minimum:',min(minors))
    print('Positive chord margins:',*slack)
    print('Last-region margin:',edge)
if __name__=='__main__':
    main(Path(sys.argv[1]))
