"""Uncalibrated mixing and asymmetric readout. Constructed counts, no laboratory data."""
from tools83 import *
import numpy as np
def interval(N,ms):
    e=math.sqrt(math.log(6/.05)/N)
    lo=[max(0,x-e) for x in ms]; hi=[min(1,x+e) for x in ms]
    if lo[0]<=0:return 0,1
    pl=lo[1]/hi[0]; pu=min(1,hi[1]/lo[0])
    zl=lo[2]/hi[0]; zu=min(1,hi[2]/lo[0])
    if pl>1 or zl>1 or zu<pl**2:raise ValueError('Incompatible data')
    l=max(0,(zl-pu*pu)/(1-pu*pu)) if pu<1 else 0
    u=min(1,(zu-pl*pl)/(1-pl*pl)) if pl<1 else 1
    return l,u
rows=[]
for p,h in [(.5,0),(.5,.6),(.5,1),(.9,.6),(.98,.6)]:
    for N in [1000,10000,100000]:
        counts=[[round(N*(.52+sign*.45*t)) for sign in (1,-1)] for t in (1,p,p*p+h*(1-p*p))]
        ms=[(a-b)/N for a,b in counts]
        v,x,y=ms
        low,high=interval(N,ms)
        assert low<=h<=high
        rows.append([p,h,N,*sum(counts,[]),x/v,(v*y-x*x)/(v*v-x*x),low,high])
save('qubit','p h N plus0 minus0 plus1 minus1 plus2 minus2 p_hat h_hat low high',rows)
# Explicit Pauli matrices verify the two-step channel over a grid of inputs.
X=np.array([[0,1],[1,0]],dtype=complex)
Y=np.array([[0,-1j],[1j,0]])
Z=np.diag([1.,-1.]);I=np.eye(2)
for p in np.linspace(0,1,11):
    for h in np.linspace(0,1,11):
        for A in [X,Y,Z]:
            rho=(I+A)/2
            mix=[(X,(1+p)/2),(Y,(1-p)/2)]
            out=sum(t*(h*(a@a@rho@a@a)+(1-h)*sum(u*(b@a@rho@a@b) for b,u in mix)) for a,t in mix)
            predicted=1. if A is Z else h+(1-h)*p*p
            assert np.max(abs(out-(I+predicted*A)/2))<1e-13
