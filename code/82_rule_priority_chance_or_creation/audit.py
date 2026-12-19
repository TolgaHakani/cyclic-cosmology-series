from modes import *
from math import log2
data=list(csv.DictReader(open('input80.csv')))
fits=list(csv.DictReader(open('inverse.csv')))
assert len(data)==96 and len(fits)==24
rows=[]
for case in fits:
    r=int(case['r']);b,s,A,B=[float(case[k]) for k in ('beta','s','A','B')]
    group=[t for t in data if int(t['r'])==r and float(t['beta'])==b and float(t['width'])==s]
    for t in group:
        x=float(t['freq'])**2
        y=float(t['amp'])**(-2)
        base=(1+x/b**2)*(1+x*s*s)
        if s: assert abs(base/(1+x*s**2)/(1+x/b**2)-1)<1e-13
        q=(y-base)/x
        e=(1+A*x+B*x*x)/y-1
        assert abs(e-x*(A-1/b**2-s*s+(B-s*s/b**2)*x-q)/y)<1e-12
        rows.append(dict(r=r,beta=b,s=s,n=t['mode'],X=x,Y=y,Yflat=base,correction_per_X=q,raw=(y-base)/y,residual=e,absorbed=1-abs(e*y/(y-base))))
save('residuals',rows)
rows=[]
for eta,alpha in [(1,0),(.8,.01),(.1,.1)]:
    L=lambda f:(1-alpha)*f+(1-eta)*(1-f)
    rows.append(dict(eta=eta,alpha=alpha,L1=L(.95),L2=L(.05),ratio=L(.95)/L(.05),bits=log2(L(.95)/L(.05))))
save('information',rows)
