"""H94. Dimensionless b=c=1. Run python kararlilik.py from this directory.
Independent of prior/yorunge.py: polar quadrature and first derivative form."""
import csv
import math
import numpy as np
from numpy import pi
from numpy.polynomial import Polynomial as Poly
from scipy.integrate import quad,solve_ivp
from scipy.optimize import brentq,minimize_scalar

def table(name,header,rows):
    with open(name+'.csv','w',newline='',encoding='utf-8') as f:
        out=csv.writer(f);out.writerow(header.split());out.writerows(rows)
def integral(fn):
    return 2*quad(fn,0,pi,epsabs=3e-13,epsrel=2e-13)[0]
class Orbit:
    def __init__(self,r,e,j,ep=.2):
        self.r,self.e,self.j,self.ep=r,e,j,ep
        Z=Poly([0.,1.]); W=1-ep*Z
        P=(1-Z*Z)*(e*e-(W**4+r)**2)-(j*W)**2
        self.l=brentq(P,-1,0,xtol=1e-15)
        self.u=brentq(P,0,1,xtol=1e-15)
        self.mid=(self.u+self.l)/2;self.amp=(self.u-self.l)/2
        D,R=divmod(P,(Z-self.l)*(self.u-Z))
        assert max(abs(R.coef))<1e-12
        self.coef=D.coef[::-1].tolist()
        self.T=integral(lambda x:self.pro(x)[0])
        self.tau=integral(lambda x:math.prod(self.pro(x)[:2]))
        self.turn=integral(lambda x:self.rate(x))/(2*pi)
        self.k0=pi/self.T
    def pro(self,x):
        z=self.mid+self.amp*math.cos(x);a=1-self.ep*z
        d=0.
        for c in self.coef:d=d*z+c
        return (a**4+self.r)/(a*math.sqrt(d)),a,self.ep*self.amp*math.sin(x)/a,z
    def rate(self,x):
        h,a,_,z=self.pro(x)
        return h*self.j*a*a/((1-z*z)*(a**4+self.r))
    def M(self,alpha,xi=0.,mass=0.,half=False,cycles=1,rtol=3e-13):
        # State (v,(v'-C f v)/k0), f=(ln a)' in conformal time, C=1-6xi.
        # f vanishes at extrema. No a'' or z'' needed.
        k0=self.k0;C=1-6*xi
        def fun(x,y):
            h,a,F,_=self.pro(x)
            d=C*F; b=h*k0
            c=(C*(1-C)*F**2/b-b*(alpha**2+(mass*a/k0)**2))
            p,q,r,s=y
            return (d*p+b*r,d*q+b*s,c*p-d*r,c*q-d*s)
        sol=solve_ivp(fun,[0,pi if half else cycles*2*pi],[1.,0.,0.,1.],method='DOP853',rtol=rtol,atol=rtol*.02)
        assert sol.success
        return sol.y[:,-1].reshape((2,2))
    def edges(self,n,xi=0.):
        # Even or odd initial states on [0,T/2]. Roots with antiperiodic
        # (odd n) or periodic (even n) continuation. n>=1, mass=0.
        roots=[brentq(lambda x:self.M(x,xi,half=True)[i,i if n%2 else 1-i],n-.41,n+.41,xtol=8e-14) for i in [0,1]]
        l,u=sorted(roots)
        tr=np.trace(self.M((l+u)/2,xi))
        assert abs(tr)>2 and tr*(-1)**n>0
        for k in [l,u]:
            assert abs(np.trace(self.M(k,xi))-2*(-1)**n)<1.e-10
        return l,u
def radius(tr):
    return np.exp(np.arccosh(max(1.,abs(tr)*.5)))
def closure():
    start=Orbit(0,1.5,.4)
    h=(1-.2*start.l)**4;l=(1-.2*start.u)**4
    def obj(r):
        j=.4*math.sqrt(1+2*r/(h+l))
        e=math.sqrt((h+r)**2+j*j*math.sqrt(h)/(1-start.l**2))
        return Orbit(r,e,j)
    r=brentq(lambda t:obj(t).turn-2/3,0,1,xtol=5e-15)
    return obj(r),start
def scan(o):
    # Symplectic midpoint product, exact frozen step of (v,(v'-fv)/k).
    a=np.linspace(.05,4.2,1661);k=o.k0*a
    def run(n):
        p,q,r,s=np.ones_like(a),np.zeros_like(a),np.zeros_like(a),np.ones_like(a)
        step=pi/n
        for t in (np.arange(n)+.5)*step:
            h,_,F,_=o.pro(t)
            x=step*h*k; y=step*F
            w=x*x-y*y
            c=1-w/2+w*w/24-w**3/720
            t=1-w/6+w*w/120-w**3/5040
            b=x*t;d=y*t
            p,q,r,s=(c+d)*p+b*r,(c+d)*q+b*s,-b*p+(c-d)*r,-b*q+(c-d)*s
        assert max(abs(p*s-q*r-1))<3e-11
        return 4*p*s-2
    y1,y2=run(1024),run(2048)
    tr=y2+(y2-y1)/3
    diff=max(abs(np.trace(o.M(a[i]))-tr[i]) for i in range(0,len(a),40))
    assert diff<5e-10
    print('scan trace error sampled',diff)
    table('tarama','alpha trace abs_lambda',zip(a,tr,map(radius,tr)))
def main():
    o,st=closure()
    print('r e j Teta Ttau turn k0',o.r,o.e,o.j,o.T,o.tau,o.turn,o.k0)
    M=o.M(1); N=o.M(1,half=True); tr=np.trace(M); lam=radius(tr)
    print('half',N,'full',M,'tr,det,lambda,log',tr,np.linalg.det(M),lam,np.log(lam))
    print('triple-cycle trace,lambda',tr**3-3*tr,lam**3)
    ref=np.diag([1.,-1.])
    diffs=[np.max(abs(M-ref@np.linalg.inv(N)@ref@N)),np.max(abs(o.M(1,cycles=3)-np.linalg.matrix_power(M,3))),np.max(abs(M-o.M(1,rtol=2.e-11))),np.max(abs(o.M(1,xi=1/6)+np.eye(2)))]
    print('reflection, triple, step, conformal',*diffs)
    assert max(diffs)<3e-10 and abs(lam-1.5743635263123)<1e-10
    print('baseline',st.T,radius(np.trace(st.M(1))))
    # Poincare section at the minimum. Fixed r and e: phi advances by 2pi rho(j).
    def phase(j):return Orbit(o.r,o.e,j).turn*2*pi
    shear=[]
    for h in [1e-3,5e-4,1e-4,5e-5,1e-5,5e-6]:
        d=(phase(o.j-2*h)-8*phase(o.j-h)+8*phase(o.j+h)-phase(o.j+2*h))/(12*h)
        shear.append([h,d,3*d,3*(phase(o.j+h)-phase(o.j))])
    table('kesit','dj dphi_dj three_dphi_dj delta_phi_three',shear)
    print('shear',shear)
    assert abs(shear[-1][1]-shear[1][1])<2e-8
    bands=[]
    for n in range(1,5):
        l,u=o.edges(n)
        opt=minimize_scalar(lambda x:-(-1)**n*np.trace(o.M(x)),bounds=(l,u),method='bounded',options={'xatol':2e-11})
        bands.append([n,l,u,l*o.k0,u*o.k0,opt.x,radius(opt.fun)])
    print('bands',bands)
    table('bantlar','n alpha_left alpha_right k_left k_right alpha_peak peak',bands)
    controls=[]
    for xi,mass in [(0,0),(1/12,0),(.15,0),(.165,0),(1/6,0),(0,.2),(0,.5),(0,1.),(1/6,.5)]:
        A=o.M(1,xi,mass)
        edges=o.edges(1,xi) if mass==0 and xi!=1/6 else ('','')
        controls.append([xi,mass,np.trace(A),radius(np.trace(A)),*edges])
    print('controls',controls)
    table('kontrol','xi mass_b trace_k0 lambda_k0 first_left first_right',controls)
    # Canonical pair (sqrt(k)v,(v'-fv)/sqrt(k)) at k=k0.
    # Reference covariance I/2 per real oscillator, no momentum sum.
    vals=[]
    for n in [0,1,2,3,5,10,15,20]:
        A=np.linalg.matrix_power(M,n)
        nb=(np.sum(A*A)-2)/4
        lower=np.sinh(n*np.log(lam))**2
        assert nb>=lower-1.e-10
        vals.append([n,lam**n,lower,nb,2*nb+1])
    table('kip','cycles max_multiplier_power n_lower n_reference energy_ratio',vals)
    print('mode',vals[:6])
    print('e-folds per unit tau',np.log(lam)/o.tau,'bound',((1-.2*o.l)/(1-.2*o.u))**2)
    scan(o)
if __name__=='__main__':main()
