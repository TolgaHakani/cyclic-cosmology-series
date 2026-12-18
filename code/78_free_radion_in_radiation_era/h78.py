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
    return dict(r=r,gplus=g,gminus=h,D=D,C=C,J=J,lambda0=l,fd_error=abs(l-fd),
                mT=mt,zeta=z,c=-z*l,S=S,Treal=T.real,Timag=T.imag,Tabs=abs(T),
                Amax01=C*1e-4/abs(T),Qeq01=S*1e-8/l)

def run(d,e):
    r,l,z=d['r'],d['lambda0'],d['zeta']
    # a_end=2. Match the initial derivative to the WKB solution at phase zero.
    t=np.linspace(0,1.5/e,6001)
    def coeff(t):
        H=e/(1+2*e*t);x=z*H**2;Z=1+x
        G=3*H-4*H*x/Z
        Gp=-6*H**2+24*H**2*x/Z-16*H**2*x*x/Z**2
        return H,Z,G,np.sqrt(l/Z-Gp/2-G**2/4)
    H,Z,G,om=coeff(t);a=np.sqrt(1+2*e*t)
    theta=cumulative_simpson(om,x=t,initial=0)
    env=np.sqrt(Z[0]*om[0]/(a**3*Z*om))
    v0=-G[0]/2-np.imag(coeff(1j*1e-16)[3])/1e-16/(2*om[0])
    def solve(rt):
        def rhs(t,y):
            _,Z,G,_=coeff(t)
            return y[1],-G*y[1]-l*y[0]/Z
        return ivp(rhs,t[-1],[1,v0],rt,t_eval=t).y
    q,v=solve(2e-12);q2=solve(2e-10)[0]
    err=abs(q-env*np.cos(theta))/env
    y=np.sqrt(a**3*Z)*q;dy=np.sqrt(a**3*Z)*(v+G*q/2)
    I=(dy**2+om**2*y**2)/(2*om)
    conv=max(abs(q-q2)/env)
    assert conv<1e-6 and max(err)<1e-4
    if e==.01:
        np.savetxt(OUT/f'trace_r{r}.csv',np.stack([t,a,q,v,env*np.cos(theta),env,I/I[0]],1),
                   delimiter=',',header='kt,a,Q,dQ,WKB,envelope,Iratio',comments='')
    return dict(r=r,eps=e,cycles=theta[-1]/(2*pi),max_scaled_error=max(err),
                envelope_end=env[-1],max_Idrift=max(abs(I/I[0]-1)),tol_difference=conv)
def forced(d):
    l,z,S=d['lambda0'],d['zeta'],d['S']
    e=.01;t=np.linspace(0,150,3001)
    def rhs(t,y):
        H=e/(1+2*e*t);Z=1+z*H**2
        return [y[1],-(3*H-4*H*(Z-1)/Z)*y[1]+(l*(H/e)**4-l*y[0])/Z]
    eq=(1+2*e*t)**-4
    qs=ivp(rhs,150,[1,-8*e],t_eval=t).y[0]
    q0=ivp(rhs,150,[0,0],t_eval=t).y[0]
    return dict(r=d['r'],initial_scale=S*e**4/l,matched_max=max(abs(qs-eq)),
                rest_max=max(abs(q0-eq)),rest_final=q0[-1],eq_final=eq[-1])
def early():
    # Universal zero-shift equation only. x=m t measured from the big bang.
    t=np.geomspace(.005,100,3000)
    y=lambda x:x**(-.25)*jv(.25,x)
    q=solve_ivp(lambda x,v:[v[1],-1.5*v[1]/x-v[0]],(t[0],t[-1]),
        [1,-jv(1.25,t[0])/jv(.25,t[0])],t_eval=t,method='DOP853',rtol=1e-12,atol=1e-14)
    error=max(abs(q.y[0]-y(t)/y(t[0])))
    assert error<1e-10
    print('regular Bessel max error',error,'ratio at H=m',y(.5)/y(t[0]))
    np.savetxt(OUT/'early.csv',np.c_[t,q.y[0],y(t)/y(t[0])],delimiter=',',header='x,Q,exact',comments='')
if __name__=='__main__':
    (OUT/'versions.txt').write_text(f'Python {platform.python_version()} NumPy {np.__version__} SciPy {scipy.__version__}'+chr(10))
    with (P/'ref77.csv').open() as f: refs=list(csv.DictReader(f))
    rows=[]; tests=[]; forces=[]
    for g in [100,inf]:
        for ref in refs:
            d=geometry(int(ref['r']),g,g);rows.append(d)
            for key,key2 in [('D','D'),('C','C'),('mT','mT_over_k')]:
                assert abs(d[key]-float(ref[key2]))<1e-8
            if g==100:
                tests.extend(run(d,e) for e in [.02,.01,.005])
                forces.append(forced(d))
    assert abs(rows[3]['lambda0']-1.5682378474)<1e-8
    write('geometry.csv',rows);write('wkb.csv',tests);write('forced.csv',forces)
    early();print('All checks passed')
