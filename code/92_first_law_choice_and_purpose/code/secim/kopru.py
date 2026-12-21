"""A binary goal encoded in a qubit. Check the mixture identity on 5,000
random pairs and verify the optimal measurement. Requires NumPy."""
import numpy as np
rng=np.random.default_rng(56091)
I=np.eye(2)
X,Y,Z=np.array([[[0,1],[1,0]],[[0,-1j],[1j,0]],[[1,0],[0,-1]]])
P=np.array([X,Y,Z])
def sample():
    v=rng.normal(size=3)
    return v*rng.random()**(1/3)/np.linalg.norm(v)
def state(v):return (I+np.tensordot(v,P,1))/2
def maxdiff(u,v,r):
    d=(v-u)/2
    A=abs(d[0]);B=np.linalg.norm(d[1:]);L=np.linalg.norm(d)
    if L==0:return 0.,I/2
    t=min(r,B/L)
    m=np.zeros(3)
    m[0]=np.copysign(np.sqrt(max(0,1-t*t)),d[0])
    if B:m[1:]=t*d[1:]/B
    return L if r>=B/L else A*np.sqrt(1-r*r)+r*B,state(m)
def test(u,v,r,theta0,theta1):
    K,M=maxdiff(u,v,r)
    rho0,rho1=state(u),state(v)
    s0=(1-theta0)*rho0+theta0*rho1
    s1=(1-theta1)*rho0+theta1*rho1
    assert np.linalg.norm(M-X@M@X,2)<=r+1e-12
    assert np.linalg.eigvalsh(M).min()>=-1e-12 and np.linalg.eigvalsh(I-M).min()>=-1e-12
    target=abs(theta1-theta0)*K
    return abs(abs(np.trace(M@(s1-s0)))-target)
worst=max(test(sample(),sample(),*rng.random(3)) for _ in range(5000))
assert worst<1e-12
print('seed 56091, max mixture residual over 5000 pairs',worst)
for r in [0,.25,.5,.8,1]:
    u=np.array([0.,-1.,0.]);v=-u
    assert test(u,v,r,.2,.8)<1e-12
    assert test(u,v,r,.5,.5)<1e-12
    K,M=maxdiff(u,v,r)
    print('r, goal contrast, source contrast for alpha=0.6:',r,round(K,4),round(.6*K,4))

