"""H77 scale/pulse audit. Run python olcek77.py (no -O). k=1.
The background here is flat in the absence of radiation. No free radion.
"""
from math import sqrt,pi,log,sinh,cosh,acosh,asinh,exp,expm1
import csv
import numpy as np
import sympy as sp
from scipy.integrate import solve_ivp, quad
from scipy.linalg import eigh_tridiagonal
from scipy.optimize import brentq

def local():
    # Israel condition in inward normal, negative endpoint; separate diagonal terms.
    rho,M,w,s=sp.symbols('rho M w s', positive=True)
    sources=sp.diag(-rho,rho/3,rho/3,rho/3)
    curvature=sp.diag(3*s,-s,-s,-s)/w
    res=curvature+(sources-sp.eye(4)*sp.trace(sources)/3)/(2*M**3)
    for j in range(4):
        assert sp.solve(res[j,j],s)==[rho*w/(6*M**3)]
    # Exact covariant R_tz and R_zz of the chosen ansatz (not a full nonlinear solution).
    t,z=sp.symbols('t z')
    coords=(t,*sp.symbols('x1:4'),z)
    a=sp.Function('a')(z)
    R=sp.Function('R')(t)
    f=sp.Function('s')(t,z)
    g=[-a*a*sp.exp(-6*f)]+[a*a*R**2*sp.exp(2*f)]*3+[a*a]
    from functools import lru_cache
    @lru_cache(None)
    def G(i,j,k):
        return ((sp.diff(g[i],coords[j]) if i==k else 0)
               +(sp.diff(g[i],coords[k]) if i==j else 0)
               -(sp.diff(g[j],coords[i]) if j==k else 0))/(2*g[i])
    def ric(j,k):
        return sp.simplify(sum(sp.diff(G(i,j,k),coords[i])-sp.diff(G(i,j,i),coords[k])
          +sum(G(i,i,l)*G(l,j,k)-G(i,k,l)*G(l,j,i) for l in range(5)) for i in range(5)))
    assert sp.simplify(ric(0,4)+3*(f.diff(t,z)+4*(R.diff(t)/R+f.diff(t))*f.diff(z)))==0
    assert sp.simplify(ric(4,4)+4*sp.diff(sp.log(a),z,2)+12*f.diff(z)**2)==0
    print("Israel and exact covariant Ricci tz, zz passed")

def integ(fn,x,y):
    return quad(fn,x,y,epsabs=2.e-15,epsrel=2.e-13)[0]

def tensor(r,D):
    # Solve on x=u/D. Eigenvalue = (D m_T/k)^2.
    def V(x):
        u=D*x
        P=(sinh(u)+r*cosh(u))/(cosh(u)+r*sinh(u))
        return D**2*(1.5+.75*P*P)
    def shoot(lam):
        sol=solve_ivp(lambda x,v:[v[1],(V(x)-lam)*v[0]],(0.,1.),(0.,1.),
                      method='DOP853',rtol=3e-13,atol=1.e-14)
        assert sol.success
        return sol.y[0,-1]
    lo=pi*pi+V(1)
    hi=pi*pi+V(0)
    assert hi<4*pi*pi+V(1)
    eig=brentq(shoot,lo-1e-9,hi+1e-9,xtol=1.e-13)
    def fd(n):
        return eigh_tridiagonal(2*n*n+np.array([V(i/n) for i in range(1,n)]),
                 -n*n*np.ones(n-2),select='i',select_range=(0,0),eigvals_only=True)[0]
    ext=(4*fd(1024)-fd(512))/3
    assert abs(ext-eig)<4e-9
    return eig/D**2

def profile(r,w):
    X=1/w
    c=r*r-1
    P=lambda x:sqrt(x*x+c)
    D=integ(lambda x:1/P(x),1,X)
    kd=integ(lambda x:1/(x*P(x)),1,X)
    J=lambda x:integ(lambda y:1/(y**3*P(y)),1,x)
    C=3*integ(lambda x:x**3*J(x)/P(x),1,X)
    if r==1: closed=(X**3-1)/3-log(X)
    else:
        def primitive(y):
            return (y*sqrt(y*y-1)-acosh(y))/(2*c**1.5)
        jd=primitive(r)-primitive(P(X)/X)
        assert abs(jd-J(X))<2e-12
        closed=(P(X)**3-3*c*P(X))*jd-log(X)+c*(1-X**-2)
    assert abs(C-closed)<1e-10
    # Positive moment from reversing integration order.
    U=lambda x: log((x+P(x))/(1+r))
    C3=12*integ(lambda x:U(x)*x**3*J(x)/P(x),1,X)
    assert 0<C3<4*D*C
    return D,kd,C,C3

def pulse(r,D,C,C3):
    # Independent arrival derivative: s and logarithm of dtr/dte, in units k=1
    def solve(e):
        def rhs(u,q):
            F,Fp,t,Y=q
            b=cosh(u)+r*sinh(u)
            P=(sinh(u)+r*cosh(u))/b
            H=e/(1+2*e*t)
            dt=exp(3*H**2*F)
            return Fp,1+3*P*Fp,dt,-12*H**3*F*dt
        m=solve_ivp(rhs,(0.,D),(0.,0.,0.,0.),method='DOP853',atol=1e-17,rtol=5e-14)
        assert m.success
        F,_,t,Y=m.y[:,-1]
        assert abs(3*F-C)<1e-12
        return expm1(Y-3*(e/(1+2*e*t))**2*F)
    # +/- expansion branches isolate odd term; Richardson extrapolate.
    odd=lambda e:(solve(e)-solve(-e))/(2*e**3)
    cubic=(4*odd(.0025)-odd(.005))/3
    assert abs(cubic/C3-1)<1e-7
    actual=-solve(.01)/.01**2
    return actual,cubic

def main():
    local()
    w=.5779741114
    X=1/w
    rows=[]
    for r in [1,2,5,10]:
        D,kd,C,C3=profile(r,w)
        actual,cubic=pulse(r,D,C,C3)
        mass2=tensor(r,D)
        row=dict(r=r,D=D,kd=kd,C=C,C3=C3,C3_transport=cubic,
          K=C/kd**2,Qpi=C*pi**2/D**2,Qbound=C*((pi/D)**2+2.25),
          mT_over_k=sqrt(mass2),QT=C*mass2,relative_cubic_pct=C3/C,
          signal_ppm_eps01=100*actual)
        print(' '.join(f'{k}={v:.10g}' for k,v in row.items()))
        rows.append(row)
    with open('olcek77.csv','w',newline='') as out:
        writer=csv.DictWriter(out,fieldnames=rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)
    for key in ['C','K','Qpi','Qbound','QT']:
        a,b=rows[0][key],rows[-1][key]
        print(key, 'first/last',a/b,'change [percent]',100*(b/a-1))
    kinf=3/8*((X**2-1)/log(X))**2
    print('K(infinity)',kinf,'change [percent]',100*(kinf/rows[0]['K']-1))
    print('Qpi(infinity)',3*pi**2/8*(X+1)**2)
    assert abs(rows[0]['C']/rows[-1]['C']-57.20101626)<1.e-7
    print('All checks passed')
if __name__=='__main__': main()
