"""Exact enumeration of all distinct behavioural threshold cells.
At most e disagreements among 64 labels in the inverted-cue block.
Run after gecis.py. Stdlib Python 3.10+.
"""
from fractions import Fraction as F
from pathlib import Path
from itertools import product
import csv
out=Path(__file__).resolve().parent
rows=[{k:int(v) for k,v in r.items() if k!='kosul'} for r in csv.DictReader((out/'kartlar.csv').open()) if r['kosul']=='ters']
def cells(z):
    rr=[r for r in rows if r['z']==z]; b=sorted({F(r['c'],r['g']) for r in rr})
    for l,h in zip([F(0)]+b,b+[None]):
        test=(l+h)/2 if h is not None else l+1
        err=sum((test*r['g']>r['c'])!=r['deger'] for r in rr)
        yield (l,h,err)
# For a pair of positive-weight intervals (l, h], the lower limit of w1/w0 is l1/h0.
pairs=[(l1/h0 if h0 else F(0),e0+e1,l0,h0,l1,h1) for (l0,h0,e0),(l1,h1,e1) in product(cells(0),cells(1))]
def bound(e):return min(x[0] for x in pairs if x[1]<=e)
def common(R):
    return min(e for _,e,l0,h0,l1,h1 in pairs if (h0 is None or l1<R*h0) and (h1 is None or l0<h1))
# Checking 1<=q1/q0<=R for constant positive value: overlap at some ratio in [1,R].
with (out/'duyarlilik.csv').open('w',newline='') as h:
    w=csv.writer(h);w.writerow(['azami_uyusmazlik','etkin_oran_infimum','R_2_deger_orani_infimum','R_2_sabit_deger_elenir'])
    for e in range(19):
        b=bound(e); w.writerow([e,str(b),str(b/2),int(b>=2)])
        if e in (0,1,2,3,4,5,6,7,8,12,18):print(e,b,b/2)
assert bound(0)==F(10,3)
for R in [1,F(3,2),2,3,F(10,3),4]:
    print('R =',R,'minimum disagreements, constant value',common(R))
assert common(1)==18 and common(4)==0 and common(2)>0
# A witness at or above the first admissible budget with R=2.
witness=next(x for x in pairs if x[1]==common(2) and x[3] and x[5] and x[4]<2*x[3] and x[2]<x[5])
print('witness intervals',witness)
