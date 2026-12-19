"""Sample original covering coordinates, without sector or folded-box reduction."""
import numpy as np,csv
from scipy.stats import qmc
from geometry import wedge,hw,H
from math import sqrt,pi,cos,sin
TOL=1e-12  # distance in units of D
LIM=1-TOL
def sample(i,a,b,c,U):
    if i==1:
        B=np.array([[1,1,0],[0,1,1],[1,0,1]])/sqrt(2)
        from itertools import product
        assert abs(abs(np.linalg.det(B))-c)<1e-12
        return float(min(np.linalg.norm(np.array(t)@B) for t in product(range(-2,3),repeat=3) if any(t))>=LIM)
    if i==6:
        L=np.array([2*a,2*b,2*c])
        if min(L)<LIM:return 0.
        X=U*L
        ok=np.ones(len(U),dtype=bool)
        for R,T in [([1,-1,-1],[a,0,0]),([-1,1,-1],[0,b,c]),([-1,-1,1],[a,-b,-c])]:
            d=X*(np.array(R)-1)+T
            d-=L*np.rint(d/L)
            ok &= (d*d).sum(axis=1)>=LIM**2
        return ok.mean()
    m=[0,0,2,4,3,6][i]
    B=np.array([[a,0],[0 if i==3 else a*.5,b]])
    if min(m*c,*(np.linalg.norm(v) for v in (B[0],B[1],B[1]-B[0])))<LIM:return 0.
    X=U[:,:2]@B
    ok=np.ones(len(U),dtype=bool)
    for j in range(1,m):
        z=min(j,m-j)*c
        if z>=LIM:continue
        t=2*pi*j/m
        d=X@np.array([[cos(t)-1,sin(t)],[-sin(t),cos(t)-1]])
        d-=np.rint(d@np.linalg.inv(B))@B
        for row in [0*B[0],B[0],-B[0],B[1],-B[1],B[0]-B[1],B[1]-B[0]]:
            ok &= ((d-row)**2).sum(axis=1)+z*z>=LIM**2
    return ok.mean()
U=qmc.Sobol(3,seed=8105).random_base2(19)
for i in (2,4,5):
    assert sample(i,1.,H,1.,U[:32])==1.
    assert sample(i,1.-1e-9,H*(1.-1e-9),1.,U[:32])==0.
with open('validation.csv','w') as fp:
    w=csv.writer(fp)
    w.writerow(['type','target','F','sobol','difference'])
    def check(i,f,a,b,c,F):
        P=sample(i,a,b,c,U)
        w.writerow(['E'+str(i),f,F,P,P-F])
        assert abs(P-F)<.0005
    for row in csv.DictReader(open('points.csv')):
        check(int(row['type'][1]),row['f'],*[float(row[k]) for k in ('a','b','c','F')])
    for i,a,c in [(3,2.2,.25),(5,2.9,1/6),(5,2.25,.4)]:
        check(i,'extra',a,a if i==3 else H*a,c,wedge(a,c,i==3))
    check(6,'extra',.84,.91,.97,hw(.84,.91,.97))
