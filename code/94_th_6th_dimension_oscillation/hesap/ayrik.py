"""Explicit finite cutoff. Checks every nonzero shell allowed by a flat 3-torus."""
from itertools import product
import numpy as np
from kararlilik import closure,table,radius
o,_=closure()
rows=[]
for beta in (1.2,1.25):
    bound=int(np.floor(4.2/beta))
    modes={}
    for n in product(range(-bound,bound+1),repeat=3):
        m=sum(a*a for a in n)
        if m and beta*np.sqrt(m)<=4.2:
            modes[m]=modes.get(m,0)+1
    for m in sorted(modes):
        alpha=beta*np.sqrt(m)
        M=o.M(alpha)
        tr=np.trace(M)
        rows.append([beta,2*o.T/beta,m,modes[m],alpha,tr,radius(tr)])
        print(beta,m,modes[m],alpha,tr,radius(tr))
    print('total',sum(modes.values()))
table('ayrik','alpha_min L_over_b n2 multiplicity alpha trace lambda',rows)
assert [(b,m) for b,_,m,_,_,tr,_ in rows if abs(tr)>2]==[(1.2,3)]
