"""Compare spin dephasing and phase-axis readout.
Finite checks only. No inferred physical parameter and no cosmological data."""
from pathlib import Path
from itertools import product
import csv
from fractions import Fraction as F
import numpy as np
from value import channel,h,upper
D=Path(__file__).resolve().parents[1]/'results'
D.mkdir(exist_ok=True)
def save(name,cols,records):
    with (D/(name+'.csv')).open('w',newline='') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow(cols.split())
        w.writerows(records)
def population(t,q):
    w=(1-t)*q
    a=t+2*w
    x=(t/a if a else F(0))
    p=(t+w,w,1-a)
    v=channel(p,(w,t+w,1-a))
    assert v[0]==t and v[1]==(1+t)/2 and v[2]==(3+t)/4
    assert v[3]==(1-a)*h(F(0))+a*h(x)
    if q==F(1,2): assert v[3]==h(t)
    if not q: assert v[3]==upper(t)
    return [t,q,*p,a,x,*v[1:]]
def spin_checks():
    I=np.eye(2);X=np.array([[0.,1.],[1.,0.]]);Z=np.diag([1.,-1.])
    def dist(u,v):return np.sum(np.abs(np.linalg.eigvalsh(u-v)))/2
    records=[]
    for eta in [F(0),F(1,2),F(4,5),F(1)]:
        # Obtain Kraus matrices through two environment states whose overlap is eta.
        K0=np.diag([1.,float(eta)]);K1=np.diag([0.,float(1-eta**2)**.5])
        assert np.allclose(K0.T@K0+K1.T@K1,I)
        for axis,A in [('X',X),('Z',Z)]:
            state=[(I+A)/2,(I-A)/2]
            for n in range(9):
                t=eta**n if axis=='X' else F(1)
                dx=[dist(*state)]+[abs(np.trace((I+B)@(state[0]-state[1])))/2 for B in (X,Z)]
                assert np.allclose(dx,[float(t),float(t) if axis=='X' else 0.,1. if axis=='Z' else 0.],atol=1e-13,rtol=0)
                # Save exact targets only; floating eigenvalue checks are hardware independent to tolerance.
                records.append([eta,n,axis,t,t if axis=='X' else 0,1 if axis=='Z' else 0])
                state=[K0@rho@K0.T+K1@rho@K1.T for rho in state]
    save('spin','eta n encoded trace_distance read_X read_Z',records)
def axis_checks():
    rows=[]
    for r,n in [(F(0),1),(F(1),1),(F(1,2),1),(F(4,5),1),(F(4,5),4),(F(4,5),8)]:
        for q in [F(0),F(1,16),F(1,8),F(1,4),F(1,2)]:
            t=r**n
            # Applying the three-outcome Markov update n times is an independent check.
            a=[F(1),F(0),F(0)];base=[q,q,1-2*q]
            for j in range(n):
                a=[r*x+(1-r)*y for x,y in zip(a,base)]
            rec=population(t,q)
            assert a==rec[2:5]
            rows.append([r,n,*rec])
    save('axis','r n t q correct_bin opposite_bin neither_bin bin_probability posterior_abs A W V',rows)
def persistence():
    rows=[]
    for p in [F(0),F(1,2),F(4,5),F(1)]:
        for n in [2,4,8]:
            probs=[]
            for seq in product([0,1],repeat=n):
                prob=F(1,2)
                for a,b in zip(seq,seq[1:]):
                    prob*=(1+p)/2 if a==b else (1-p)/2
                probs.append([seq,prob])
            assert sum(k for _,k in probs)==1
            equal=sum(k for seq,k in probs if len(set(seq))==1)
            corr=sum(k*(1 if seq[0]==seq[-1] else -1) for seq,k in probs)
            assert equal==((1+p)/2)**(n-1) and corr==p**(n-1)
            rows.append([p,n,equal,corr])
    save('persistence','copy_probability epochs all_equal endpoint_correlation',rows)
if __name__=='__main__':
    spin_checks();axis_checks();persistence()
    print('72 pairs of spin inputs, 30 phase readouts and 12 label checks verified.')
