"""Two classical bits, two lossless arrangements and one restricted reader.
Independent exact cross-check of the risk-ratio threshold using forced v constant.
Python 3.10+ standard library. Run after gecis.py.
"""
from pathlib import Path
from itertools import product
from fractions import Fraction as F
import csv
out=Path(__file__).resolve().parent
def accuracy(order,target,slot):
    # Enumerate each deterministic decision rule on the observed bit.
    return max(F(sum(rule[x[order[slot]]] == x[target] for x in product([0,1],repeat=2)),4)
               for rule in product([0,1],repeat=2))
with (out/'okur.csv').open('w',encoding='utf8',newline='') as f:
    w=csv.writer(f);w.writerow(['soru','gorunen_yuva','BC','CB','esit_kura','okuru_gozeten_duzen'])
    for target,slot in product([0,1],repeat=2):
        a,b=[accuracy(order,target,slot) for order in [(0,1),(1,0)]]
        assert {a,b}=={F(1),F(1,2)} and (a+b)/2==F(3,4)
        chosen='BC' if target==slot else 'CB'
        assert (a if chosen=='BC' else b)==1
        w.writerow(['BC'[target],slot+1,a,b,(a+b)/2,chosen])
print('All 4 reader cases checked. Reader-aware 1, fixed fair draw 3/4.')
rows=[tuple(int(r[k]) for k in ['g','c','z','deger']) for r in csv.DictReader((out/'kartlar.csv').open()) if r['kosul']=='ters']
def err(w0,w1):return sum(((w0,w1)[z]*g>c)!=y for g,c,z,y in rows)
assert err(F(11,20),F(11,10))==7
# w0 positive, w1 <= 2*w0. Largest w1 compatible with w0 need not
# be optimal beyond the target 2; clamp it at the actual z=1 weight.
# For any w0 this minimizes disagreements in block z=1. Evaluate
# all threshold and interior representatives along this piecewise curve.
knots=sorted({F(0),F(1)}|{F(c,(1+z)*g) for g,c,z,_ in rows})
t=knots[1:]+[(a+b)/2 for a,b in zip(knots,knots[1:])]+[knots[-1]+1]
assert min(err(x,min(2*x,2)) for x in t)==7
print('Independent check: R=2, v fixed, minimum disagreements 7 of 64.')

