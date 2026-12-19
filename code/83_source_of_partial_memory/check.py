"""Direct simulations distinct from the moment and Fourier calculations."""
from tools83 import *
import numpy as np
rng=np.random.default_rng(8301)
rows=[]
for n,w in groups():
    if n not in [4,13,49]: continue
    for r in [0.,.5,.8,1.]:
        N=240000
        x=rng.uniform(0,2*np.pi,N)
        S=w[0]*np.cos(x)
        for z in w[1:]:
            x=np.where(rng.random(N)<r,x+np.pi*rng.integers(0,2,N),rng.uniform(0,2*np.pi,N))
            S+=z*np.cos(x)
        V,K=moments(w,r)
        y=S*S; a=np.mean(y); b=np.mean(y*y)/a**2
        # i.i.d. histories, delta-method standard error of raw moment ratio
        se=np.std(y*y/a**2-2*b*y/a,ddof=1)/math.sqrt(N)
        rows.append([n,r,N,*[float(k) for k in (V,a,K,b,se,(b-K)/se)]])
        assert abs(b-K)<6*se
save('simulation','n r N V sampleV K sampleK se z',rows)
# Old and new remnants; check gain cancellation.
rows=[]
for ell in (1,4,10):
    N=160000
    r=.8; sigma=.1
    x=rng.uniform(0,2*np.pi,N)
    y=x.copy()
    for _ in range(ell):
        y=np.where(rng.random(N)<r,y+rng.integers(0,2,N)*np.pi+rng.normal(0,sigma,N),rng.uniform(0,2*np.pi,N))
    u,v=np.exp(2j*x),np.exp(2j*y)
    gains=[1+.2j,.8+.4j,.6-.3j,1.3+.2j]
    z=[g*t+.25*(rng.normal(size=N)+1j*rng.normal(size=N)) for g,t in zip(gains,[u,u,v,v])]
    c=lambda i,j:np.mean(z[i-1]*np.conj(z[j-1]))
    q=c(1,3)*c(4,2)/(c(1,2)*c(4,3))
    err=c(1,3)*c(2,4)-c(1,4)*c(2,3)
    truth=r**(2*ell)*math.exp(-4*ell*sigma**2)
    rows.append([ell,N,float(truth),float(q.real),float(q.imag),float(abs(err))])
    assert abs(q-truth)<.012
save('records','ell N Q2 real imag minor_abs',rows)
