"""Reconstruct the four physical clock records by backwards Fourier propagation.
Check attainable protocols and genuinely conditional POVMs by the Born rule.
No clock trajectories or channel noise are sampled. Random protocols are stress tests.
"""
from collections import defaultdict
from itertools import product
from pathlib import Path
import csv
import math
import numpy as np

I=np.eye(2); X=np.array([[0.,1.],[1.,0.]])
Z=np.diag([1.,-1.]); Y=1j*X@Z
U=np.diag([1.,1j])@(X+Z)/np.sqrt(2.)
tensor=np.kron
V=np.eye(4)[:,[1,2]]
rng=np.random.default_rng(90881)

def moment(coeffs, law, params):
    s,q,v,a,d,g=params
    terms={(coeffs[-1],0):1.}
    for m,interval in zip(coeffs[-2::-1],(d,g,d)):
        for _ in range(interval):
            new=defaultdict(float)
            for (n,l),c in terms.items():
                new[n,l+n]+=s*c
                if n!=0: continue
                u=c*(1-s)
                if law=='K':
                    new[0,l]+=u
                elif law=='R':
                    new[0,l]+=u*(1-a)
                    new[0,0]+=u*a*q**abs(l)
                elif law=='Y':
                    new[0,l]+=u*(1-a/2)
                    new[0,-l]+=u*a/2
            terms=new
        terms={(n+m,l):c for (n,l),c in terms.items()}
    return sum(c*q**abs(l) for (n,l),c in terms.items() if n==0)

def records(params):
    s,q,v,a,d,g=params
    T=v**4*s**(2*d)*(1-q**(2*d))*(1-(1-a*(1-s))**g)/16
    bits=list(product((0,1),repeat=4))
    rho=np.empty((3,16,16))
    for law_id,law in enumerate('KRY'):
        for i,row in enumerate(bits):
            for j,col in enumerate(bits):
                f=tuple(z-w for z,w in zip(row,col))
                rho[law_id,i,j]=v**sum(map(abs,f))*moment(f,law,params)/16
    A=np.zeros((16,16));B=np.zeros_like(A)
    A[5,10]=A[10,5]=B[6,9]=B[9,6]=1.
    assert np.max(abs(rho-rho.transpose(0,2,1)))<1e-13
    assert np.max(abs(np.trace(rho,axis1=1,axis2=2)-1))<1e-13
    assert np.linalg.eigvalsh(rho).min()>-1e-13
    assert abs(rho[0]-rho[1]-T*B).max()<1e-13
    assert abs(rho[2]-rho[1]-T*(A+B)/2).max()<1e-13
    return T,rho

def channel(rho,K,p):
    L=tensor(K,np.eye(4)); B=L@rho@L.conj().T
    partial=B.reshape(3,2,4,2,4).trace(axis1=1,axis2=3)
    return p*B+(1-p)*tensor(I/2,partial)

def bell(rho,p):
    # The even-parity sector of 12 always produces the guess R.
    even=np.eye(4)-V@V.T
    ans=np.trace(tensor(even,np.eye(4))@rho[1]).real/3
    states=channel(rho,U@V.T,p)
    uu=tensor(I,U); eye=np.eye(4)
    for z,x in product((1,-1),repeat=2):
        proj=(eye+z*tensor(Z,Z))@(eye+x*tensor(X,X))/4
        E=uu.conj().T@proj@uu
        for sign in (1,-1):
            F=(I+sign*X)/2
            label=np.argmax(sign*np.array([z+x,-z-x,z-x]))
            ans+=np.trace(tensor(E,F)@states[label]).real/3
    return ans

def classical(rho):
    A=tensor(tensor(X,X),tensor(X,X))
    return (np.trace((np.eye(16)+A)@rho[0])+np.trace((np.eye(16)-A)@rho[1]))/6

def isometry(rows,cols):
    return np.linalg.qr(rng.normal(size=(rows,cols))+1j*rng.normal(size=(rows,cols)))[0]

def povm(dim,n):
    mats=isometry(2*n,dim).reshape(n,2,dim)
    return mats.conj().transpose(0,2,1)@mats

def random_trial(rho,T):
    # Full 12 -> qubit instrument. For each outcome m of a joint measurement
    # on output+3, select a fresh complex ternary POVM on qubit 4.
    probs=np.zeros(4); grid=np.array([0.,2/3,0.9,1.])
    upper=np.zeros(4)
    for K in isometry(8,4).reshape(4,2,4):
        block=(K@V@U.conj().T)
        B=block.conj().T@block
        wt=B.trace().real/2
        b=(Y@B).trace().real/(2*wt)
        fac=math.sqrt(max(0,1-b*b))
        a=np.hypot((X@B).trace().real,(Z@B).trace().real)/(2*wt)
        r=a/fac if fac else 0.
        assert 0<=r<=1+1e-13
        k=math.sqrt(max(0.,1-r*r))
        upper+=wt*fac*np.interp(grid,[0,2/3,1],[r,1-r*r*k*k/12,1+k/2])
        effects=np.zeros((3,8,8),complex)
        for E in povm(4,5):
            F=povm(2,3)
            effects+=tensor(E,F)
        assert abs(effects.sum(axis=0)-np.eye(8)).max()<1e-12
        for j,p in enumerate(grid):
            probs[j]+=np.einsum('jab,jba->',effects,channel(rho,K,p)).real/3
    assert abs(probs[0]*(1-grid)+probs[-1]*grid-probs).max()<1e-13
    scores=(3*probs-1)/T
    assert (scores-upper).max()<1e-10
    return (scores-upper).max()

if __name__=='__main__':
    rows=[]; worst=0; slacks=[]
    root=0.6634677260732097
    assert abs(root+1/math.sqrt(1-root**2)-2)<1e-15
    grid=[0.,1/3,.5,.66,root,.664,.665,2/3,.68,1/math.sqrt(2),.8,.9,1.]
    scenarios=[(.8,.75,.9,.5,2,3),(2/3,1/3,3/5,2/5,1,2),(.8,.75,.9,.5,2,0)]
    for m,pars in enumerate(scenarios,1):
        T,rho=records(pars)
        for p in grid:
            pc=classical(rho);pb=bell(rho,p)
            score=max(1.,1.5*p)
            pa=(1+T*score)/3
            block=(p+1/math.sqrt(1-p*p))/2 if root<p<1/math.sqrt(2) else score
            worst=max(worst,abs(pc-(1+T)/3),abs(pb-(1/3+p*T/2)),abs(max(pc,pb)-pa))
            rows.append([m,p,T,pc,pb,pa,(1+T*block)/3,1e6*T*(block-score)/3])
        if T>0: slacks.extend(random_trial(rho,T) for _ in range(250))
    assert worst<1e-12
    print('Direct Born comparison rows:',len(rows),'max error:',worst)
    print('Random protocols:',len(slacks),'channel values per protocol: 4')
    print('Max score minus branch bound:',max(slacks))
    output=Path(__file__).resolve().parents[1]/'data'/'born90.csv'
    with output.open('w',encoding='utf8',newline='') as stream:
        file=csv.writer(stream,lineterminator='\n')
        file.writerow(['case','p','T','P_classical_direct','P_Bell_direct','P_sequential_opt','P_block_lower_bound','block_floor_gain_per_million'])
        for row in rows: file.writerow([row[0]]+[format(x,'.14g') for x in row[1:]])
