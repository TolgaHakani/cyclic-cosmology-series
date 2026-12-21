"""TH-kubit. Test the proposed qubit extension for imperfectly exchanged states.
Run with Python 3.10+, NumPy and SciPy. No network or device required.
"""
from pathlib import Path
from itertools import product
from math import hypot,sqrt
import numpy as np
import csv, scipy
from scipy.optimize import minimize
out=Path(__file__).resolve().parent
X,Y,Z=np.array([[[0,1],[1,0]],[[0,-1j],[1j,0]],[[1,0],[0,-1]]])
P=np.array([X,Y,Z])
I=np.eye(2)
def theory(A,B,r):
    D=hypot(A,B)
    return D if D==0 or D*r>=B else A*sqrt(max(0,1-r*r))+B*r

def independent(A,B,r):
    # An arbitrary binary effect M=(c I+x X+y Y+z Z)/2. Target has z=0.
    # Optimize ALL three Bloch components plus bias under PSD constraints.
    # For r=0 enforce y=z=0 as linear equalities (bounds).
    def f(w):return -A*w[1]-B*w[2]
    def feasible(w):
        c,x,y,z=w
        s=x*x+y*y+z*z
        return [c*c-s,(2-c)**2-s]+([r*r-y*y-z*z] if r>0 else [])
    lim=[(0,2),(-1,1),(-r,r),(-r,r)]
    res=minimize(f,[1,0,0,0],jac=lambda w:np.array([0.,-A,-B,0.]),constraints={'type':'ineq','fun':feasible},
                 bounds=lim,method='SLSQP',options={'maxiter':500,'ftol':1e-10})
    c,x,y,z=res.x
    M=(c*I+x*X+y*Y+z*Z)/2
    err=max(0,-np.linalg.eigvalsh(M).min(),np.linalg.eigvalsh(M).max()-1,
            np.linalg.norm(M-X@M@X,2)-r)
    if not res.success or err>1e-8:raise RuntimeError((A,B,r,res.message,err))
    rho1=(I+A*X+B*Y)/2;rho2=I-rho1
    return abs(np.trace(M@(rho1-rho2)).real),err
with open(out/'kor20.csv','w',encoding='utf-8',newline='') as fh:
    writer=csv.writer(fh)
    writer.writerow(['A','B','r','analytic','numeric','abs_error','constraint_violation','contrast_after_reporting'])
    e=[]
    for (A,B),r in product([(0,1),(.03,.80),(.60,.80),(0,0)],[0,.25,.50,.80,1]):
        an=theory(A,B,r);v,err=independent(A,B,r)
        e.append(abs(an-v))
        writer.writerow([A,B,r,format(an,'.12f'),format(v,'.12f'),format(e[-1],'.3e'),format(err,'.3e'),format(.60*an,'.12f')])
assert max(e)<1e-8
print('numpy',np.__version__,'scipy',scipy.__version__)
print('20 independent SLSQP checks, max |analytic - numeric| =',format(max(e),'.3e'))
rng=np.random.default_rng(91034)
def unit(n):
    t=rng.standard_normal(n)
    return t/np.linalg.norm(t)
def rho(b):
    return (I+np.einsum('i,ijk->jk',b,P))/2
N=5000
maxgap=maxover=maxpost=0.
maxdefect=0.
for k in range(N):
    # Random mixed states, nonzero common Bloch offset allowed.
    u,v=unit(3)*rng.random()**(1/3),unit(3)*rng.random()**(1/3)
    if k%4==0: v=u*[1,-1,-1]
    if k%17==1: v=u.copy()
    if k%23==2: v=u*[-1,1,1]
    r=(0.,1.,rng.random(),rng.random(),rng.random())[k%5]
    R,S=rho(u),rho(v)
    d=(u-v)/2;A=abs(d[0]);B=np.linalg.norm(d[1:]);D=np.linalg.norm(d)
    K=theory(A,B,r)
    standard=np.sum(abs(np.linalg.eigvalsh(R-S)))/2
    assert abs(standard-D)<1e-12
    m=np.zeros(3)
    if D:
        if B<=r*D: m=d/D
        else:
            m[0]=np.sign(d[0])*sqrt(1-r*r)
            m[1:]=r*d[1:]/B
    best=rho(m)
    # A deliberately biased, otherwise random feasible effect.
    c=2*rng.random()
    m0=unit(3)*min(c,2-c)*rng.random()
    m0[1:]*=min(1.,r/max(np.linalg.norm(m0[1:]),1e-16))
    random_effect=rho(m0)+(c-1)*I/2
    for i,M in enumerate([best,random_effect]):
        vals=np.linalg.eigvalsh(M)
        maxdefect=max(maxdefect,-vals[0],vals[1]-1,np.linalg.norm(M-X@M@X,2)-r)
        p,q=np.trace(M@R).real,np.trace(M@S).real
        delta=abs(p-q)
        if i==0: maxgap=max(maxgap,abs(K-delta))
        maxover=max(maxover,delta-K)
        a,b=rng.random(2)
        new=abs((a*p+b*(1-p))-(a*q+b*(1-q)))
        maxpost=max(maxpost,abs(new-abs(a-b)*delta))
        assert new<=delta+1e-12
    assert K<=D+1e-12 and K<=A+r*B+1e-12
    if A==0:assert abs(K-r*D)<1e-12
print(N,'state pairs, seed 91034; max residuals:')
for lab,t in [('saturation',maxgap),('over bound',maxover),('feasibility',maxdefect),('postprocessing identity',maxpost)]:
    print(lab,format(t,'.3e'));assert t<1e-12
# Independent repetition for the restricted reporting grid of article 91.
n=0;worst=0.
for u in np.arange(601)/600:
    for H in P:
        z=np.array([np.cos(np.pi*u),np.sin(np.pi*u),0.])
        R=rho(z);S=X@R@X;M=(I+H)/2
        p,q=[np.trace(M@s).real for s in (R,S)]
        for a,b in product(np.arange(11)/10,repeat=2):
            new=abs((a*p+b*(1-p))-(a*q+b*(1-q)))
            worst=max(worst,new-abs(p-q));n+=1
assert n==218163 and worst<1e-12
print(n,'reporting checks, largest excess',format(worst,'.3e'))

