"""Draft 2. Sensitivity to rounding, an alternative angle law, and a null check."""
from itertools import product
from decimal import Decimal
from tools83 import csv,math,moments,save,groups
def rms(w): return math.sqrt(moments(w,0)[0])
def root3(w):
    if moments(w,1)[1]<3: return ''
    lo,hi=0.,1.
    for _ in range(60):
        x=(lo+hi)/2
        if moments(w,x)[1]<3:lo=x
        else:hi=x
    return (lo+hi)/2
with open('input64.csv') as fh:
    rows=[]
    for row,(n,w) in zip(csv.DictReader(fh),groups()):
        edges=[]
        for k in ['c','b_over_1mc','d','p']:
            x=Decimal(row[k])
            d=Decimal('0.5').scaleb(x.as_tuple().exponent)
            edges.append([float(x-d),float(x+d)])
        # For 0 < t,c < 1 and positive p,d every weight is nondecreasing
        # in every coordinate. Box extrema for rms are thus attained at corners.
        vals=[]
        for c,t,d,p in product(*edges):
            z=[d+p*(c**m+t*(1-c**m)) for m in range(n)]
            vals.append(rms(z))
        assert min(vals)<=rms(w)<=max(vals)
        rows.append((n,rms(w),min(vals),max(vals),root3(w),root3([1]*n)))
save('rounding','n rms box_min box_max weighted_root equal_root',rows)
ell=4
r=.8
scale=.05
def q(j):return r**(2*ell)*math.exp(-2*ell*scale*j)
a,b,c=[q(j) for j in (2,4,6)]
ratio=c**3*a**5/b**8
assert abs(a*c-b*b)<1e-14 and abs(ratio-math.exp(8*ell*scale))<1e-11
v=7/18
shared=(v/(1+v))**2
assert abs(shared-.0784)<1e-15
save('controls','ell r cauchy_scale Q2 Q4 Q6 ratio shared_variance null_Q1 null_Q2',[(ell,r,scale,a,b,c,ratio,v,shared,shared)])
