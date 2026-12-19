"""Direct strong-form check. Run from any directory after reproduction."""
from pathlib import Path
import csv
import numpy as np
from scipy.linalg import eig,solve
from scipy.optimize import brentq
from scipy.integrate import quad
from scipy.interpolate import BarycentricInterpolator
from scipy.special import roots_legendre
root=Path(__file__).resolve().parent
def read(name):
    return np.genfromtxt(root/'out'/(name+'.csv'),delimiter=',',names=True)
spec,geo=read('spectrum'),read('geo')
w,g=.5779741114,100.
def check(r,N):
    b=lambda u:np.cosh(u)+r*np.sinh(u)
    D=brentq(lambda u:b(u)-1/w,0,1,xtol=1e-15)
    j=np.arange(N+1)
    u=(1-np.cos(np.pi*j/N))*D/2
    weights=(-1.)**j
    weights[[0,-1]]*=.5
    L=weights[None,:]/weights[:,None]/(u[:,None]-u[None,:]+np.eye(N+1))
    L-=np.diag(L.sum(axis=1))
    A=-L@L-((np.sinh(u)+r*np.cosh(u))/b(u))[:,None]*L+2*np.eye(N+1)
    A[0]=-g*L[0]
    A[-1]=g*L[-1]
    lam,V=eig(A)
    ids=np.argsort(lam.real)[:32]
    assert max(abs(lam[ids].imag))<1e-8 and min(lam[ids].real)>0
    mu=np.sqrt(lam[ids].real)
    F=V[:,ids].real
    F/=F[0].copy()
    z,q=roots_legendre(240)
    z=(1+z)*D/2
    q*=D/2
    def interp(t):return BarycentricInterpolator(u,t,wi=weights)(z)
    f,df=interp(F),interp(L@F)
    J=(q*b(z))@(f*f+.5*df*df)
    I=np.array([quad(lambda v:b(v)**-3,0,t,epsabs=2e-15)[0] for t in u])
    K=I[-1]*b(D)**2*F[-1]/J
    T=.5*(1-b(D)**2*F[-1]*np.exp(1j*D*mu))+1.5j*mu*((q*b(z)**2)@(f*np.exp(1j*z[:,None]*mu)))
    G=b(u)**-2+2*(np.sinh(u)+r*np.cosh(u))*I
    S=b(u)**2*solve(A,G)
    ref=spec[spec['r']==r]
    vals=[mu,J,K,F[-1],T]
    targets=[ref[n] for n in ['mu','J','K','fD']]+[ref['Tre']+1j*ref['Tim']]
    errors=[max(abs(x/y-1)) for x,y in zip(vals,targets)]
    delta=geo['delta'][geo['r']==r][0]
    errors.append(abs((S[-1]-S[0])/(2*delta)-1))
    assert max(errors)<1e-6
    return [r,N,*errors]
with (root/'out'/'chebyshev.csv').open('w',newline='') as f:
    wr=csv.writer(f)
    wr.writerow(['r','degree','mu_rel','J_rel','K_rel','fD_rel','complex_T_rel','delta_rel'])
    for r in [1,2,5,10]:
        for n in (88,112):
            row=check(r,n)
            wr.writerow(row)
            print(r,n,max(row[2:]))
