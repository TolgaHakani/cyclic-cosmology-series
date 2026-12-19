"""Paper 78, projected homogeneous dynamics. k=1, time since start."""
from pathlib import Path
import csv, platform
import numpy as np
import scipy
from scipy.integrate import solve_ivp, quad, cumulative_simpson
from scipy.optimize import brentq
from scipy.special import jv
from scipy.linalg import eigh_tridiagonal
from math import pi,log,sqrt,inf
P=Path(__file__).resolve().parent
OUT=P/'out'; OUT.mkdir(exist_ok=True)
w=.5779741114
def ivp(fun,t,y,rt=2e-12,**kw):
    s=solve_ivp(fun,(0,t),y,method='DOP853',rtol=rt,atol=rt*.01,**kw)
    assert s.success
    return s
def write(name,rows):
    with (OUT/name).open('w',newline='') as f:
        a=csv.DictWriter(f,fieldnames=rows[0]);a.writeheader();a.writerows(rows)

def geometry(r,g,h):
    D=log((1/w+sqrt(w**-2+r*r-1))/(1+r))
    b=lambda u: np.cosh(u)+r*np.sinh(u)
    p=lambda u: (np.sinh(u)+r*np.cosh(u))/b(u)
    def solve(l):
        return ivp(lambda u,y:(y[1],(2-l)*y[0]-p(u)*y[1],y[3],1+3*p(u)*y[3]),D,
                   [1,-l/g,0,0],dense_output=True)
    def resid(l):
        f,d,*_=solve(l).y[:,-1]
        return d-l*f/h
    l=2. if g==h==inf else brentq(resid,0,2,xtol=2e-14)
    s=solve(l).sol
    assert abs(resid(l))<1e-10 and min(s(np.linspace(0,D,501))[0])>0
    def integral(fun):
        return quad(lambda u:fun(u,*s(u)),0,D,epsabs=1e-14,epsrel=1e-11)[0]
    J=integral(lambda u,f,d,F,v:b(u)*(f*f+d*d/2))
    W=integral(lambda u,f,d,F,v:b(u)*f*f)+1/g+s(D)[0]**2/(w*h)
    assert abs(2*J-l*W)<1e-10
    C=3*s(D)[2]
    z=6*integral(lambda u,f,d,F,v:b(u)*(f*f+d*d/2)*F)/J
    S=12*integral(lambda u,f,d,F,v:f*v*v/b(u))/J
    mu=sqrt(l)
    T=(1-s(D)[0]/w**2*np.exp(1j*mu*D))/2+1.5j*mu*sum(
        phase*integral(lambda u,f,d,F,v:b(u)**2*f*fn(mu*u))
        for phase,fn in [(1,np.cos),(1j,np.sin)])
    assert 0<z<2*C and S>0
    def grid(n):
        x=np.linspace(0,D,n+1);dx=D/n
        a=b(x)*dx;a[[0,-1]]*=.5
        m=a.copy();m[0]+=1/g;m[-1]+=b(D)/h
        k=b(x[:-1]+dx/2)/dx
        return eigh_tridiagonal((2*a+np.r_[k,0]+np.r_[0,k])/m,
               -k/np.sqrt(m[:-1]*m[1:]),select='i',select_range=(0,0),eigvals_only=True)[0]
    fd=(4*grid(200)-grid(100))/3
    assert abs(l-fd)<1e-7
    # First tensor eigenvalue via Dirichlet partner
    def tensor(q):
        return ivp(lambda x,y:(y[1],(D**2*(1.5+.75*p(D*x)**2)-q)*y[0]),1,[0,1]).y[0,-1]
    mt=sqrt(brentq(tensor,pi*pi,4*pi*pi))/D
    return dict(I=integral(lambda u,f,d,F,v:b(u)**-3),B=integral(lambda u,f,d,F,v:b(u)*f),Phi=s(D)[0]/w**2,r=r,gplus=g,gminus=h,D=D,C=C,J=J,lambda0=l,fd_error=abs(l-fd),
                mT=mt,zeta=z,c=-z*l,S=S,Treal=T.real,Timag=T.imag,Tabs=abs(T),
                Amax01=C*1e-4/abs(T),Qeq01=S*1e-8/l)

if __name__=='__main__':
    rows=[]
    for r in [1,2,5,10]:
        d=geometry(r,100,100)
        K=d['Phi']*d['I']/d['J']
        U=K*1e-4/d['lambda0']
        d.update(K=K,U=U,threshold=d['Qeq01']/U,static_pulse=(1-d['Phi'])*U/2)
        rows.append(d)
    write('geometry.csv',rows)
