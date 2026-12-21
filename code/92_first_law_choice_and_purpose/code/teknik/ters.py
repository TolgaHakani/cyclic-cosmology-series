"""Inverse sensitivity checks, using angular coordinates and independent bisection."""
import numpy as np, csv
from pathlib import Path
from math import sqrt, hypot
from scipy.optimize import bisect
def lower(A,B,c):
    D=hypot(A,B)
    if c>D: raise ValueError("incompatible contrast")
    if c<=A: return 0.
    # Rationalized form of (B*c-A*sqrt(D**2-c**2))/D**2
    return (c-A)*(c+A)/(B*c+A*sqrt((D-c)*(D+c)))
def limit(A,B,r):
    D=hypot(A,B)
    return D if D*r>=B else A*sqrt(1-r*r)+B*r
rng=np.random.default_rng(91035)
worst=0.;worst2=0.;worst3=0.
for i in range(5000):
    a,b=abs(rng.normal(size=2));D=hypot(a,b)
    A,B=a/D,b/D
    c=A+(hypot(A,B)-A)*rng.uniform(.001,.999)
    r=lower(A,B,c)
    opt=bisect(lambda t:limit(A,B,t)-c,0.,1.,xtol=1e-14)
    worst=max(worst,abs(opt-r));worst2=max(worst2,abs(limit(A,B,r)-c))
    v=rng.uniform(-.5,.5,size=3);w=v+rng.normal(0.,.02,size=3)
    t=rng.uniform(0.,1.)
    F=lambda x: limit(abs(x[0]),hypot(*x[1:]),t)
    worst3=max(worst3,abs(F(v)-F(w))-np.linalg.norm(v-w))
assert worst<1e-8 and worst2<1e-12 and worst3<1e-12
print("5000 checks, seed 91035. Worst bisection, forward, Lipschitz excess:",worst,worst2,worst3)
with (Path(__file__).resolve().parent/'ters.csv').open('w',encoding='utf-8',newline='') as fh:
    wr=csv.writer(fh);wr.writerow(['A','B','contrast','min_sensitivity','max_contrast_at_min'])
    for A,B,c in [(0,0,0),(0,.8,.4),(.4,0,.2),(.3,.4,.3),(.3,.4,.43),(.3,.4,.45),(.3,.4,.5)]:
        r=lower(A,B,c);wr.writerow([A,B,c,r,limit(A,B,r)])
        if c>A:assert abs(limit(A,B,r)-c)<1e-12
try: lower(.3,.4,.51)
except ValueError: print('c > D excluded')
else: raise AssertionError
print('X conjugacy counterexample: u=(0,.5,0), v=(0,.1,0), A=0, B=.2')
print('At A=.3, B=.4, r=1, maximum =',limit(.3,.4,1.))
print('Two observations of binary map: hidden constraints and extension counts')
from itertools import product
for k in range(5):
    ext=[x for x in product((0,1),repeat=4) if x[:k]==(1,)*k]
    print(k,len(ext));assert len(ext)==2**(4-k)
