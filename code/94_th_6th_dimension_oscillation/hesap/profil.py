"""A one-parameter smooth deformation with fixed W at the two poles.
Same scale endpoints as earlier run. Units b=c=1, polar angle x in [0,pi]."""
import numpy as np
from numpy.polynomial import Polynomial as Poly
from scipy.special import roots_legendre
from scipy.optimize import brentq
from kararlilik import closure,Orbit,table,integral
from math import pi,sqrt,cos,sin
orig,ref=closure()
amin=1-.2*ref.u;amax=1-.2*ref.l
def setup(delta):
    Z=Poly([0.,1.])
    B=1+delta*(1-Z**2);kap=.2/(1+2*delta/3)
    W=1-kap*Z*(1+delta-delta*Z**2/3)
    S=(1-Z**2)*B**2
    return Z,B,kap,W,S
class Model(Orbit):
    def __init__(self,d,r):
        Z,B,kap,W,S=setup(d)
        self.d,self.r,self.kap=d,r,kap
        self.u=brentq(lambda z:W(z)-amin,-1,1,xtol=1e-15)
        self.l=brentq(lambda z:W(z)-amax,-1,1,xtol=1e-15)
        u,l=self.u,self.l;self.mid=.5*(u+l);self.amp=.5*(u-l)
        h=amax**4;y=amin**4
        self.j=sqrt((h-y)*(h+y+2*r)/(amin**2/S(u)-amax**2/S(l)))
        self.e=sqrt((h+r)**2+self.j**2*amax**2/S(l))
        P=S*((h-W**4)*(h+W**4+2*r)+self.j**2*amax**2/S(l))-(self.j*W)**2
        D,R=divmod(P,(Z-l)*(u-Z))
        assert max(abs(R.coef))<1.e-10
        self.coef=D.coef[::-1].tolist()
        self.T=integral(lambda t:self.pro(t)[0])
        self.tau=integral(lambda t:self.pro(t)[0]*self.pro(t)[1])
        self.turn=integral(lambda x:self.rate(x))/(2*pi)
        self.k0=pi/self.T
    def pro(self,t):
        z=self.mid+self.amp*cos(t);B=1+self.d*(1-z*z)
        a=1-self.kap*z*(1+self.d-self.d*z*z/3)
        D=0
        for c in self.coef:D=D*z+c
        return (a**4+self.r)*B/(a*sqrt(D)),a,self.kap*B*self.amp*sin(t)/a,z
    def rate(self,x):
        h,a,_,z=self.pro(x)
        return h*self.j*a*a/((1-z*z)*(1+self.d*(1-z*z))**2*(a**4+self.r))
def tune(d):
    return Model(d,brentq(lambda r:Model(d,r).turn-2/3,0,1024,xtol=1.e-13))
def limit(d):
    Z,B,kap,W,S=setup(d)
    base=Model(d,0.)
    l,u=base.l,base.u
    X,Y=amax**4,amin**4
    J=2*(X-Y)/(amin**2/S(u)-amax**2/S(l))
    P=S*(2*(X-W**4)+J*amax**2/S(l))-J*W**2
    D,rem=divmod(P,(Z-l)*(u-Z))
    assert max(abs(rem.coef))<1e-10
    def f(t):
        z=base.mid+base.amp*cos(t)
        return sqrt(J)*W(z)*B(z)/(S(z)*sqrt(D(z)))
    return integral(f)/(2*pi)
def fieldcheck():
    import sympy as sp
    y,d,c=sp.symbols('y d c',real=True)
    R=sp.sin(y)*(1+d*sp.sin(y)**2)
    W=1-c*((1+d)*sp.cos(y)-d*sp.cos(y)**3/3)
    assert sp.trigsimp(W.diff(y)-c*R)==0
    assert sp.trigsimp(R.diff(y,2)+sp.sin(y)*(1-6*d+9*d*sp.sin(y)**2))==0
    # General identity for any R and W'=cR, using derivative along chi
    R,P,Q,W=sp.symbols("R P Q W",nonzero=True)
    def dx(f):return P*f.diff(R)+Q*f.diff(P)+c*R*f.diff(W)
    K=-Q/R;F=K-2*c*P/W+3*(c*R/W)**2;V=-4*c*P/W-6*(c*R/W)**2
    assert sp.cancel(dx(V)-4*F*c*R/W)==0
    assert sp.cancel(K-4*c*P/W-F-V/2)==0
    assert sp.cancel(-(2*c*P/W+3*(c*R/W)**2)-V/2)==0
    print('warp, curvature, Einstein, sigma identities OK')
def free(d):
    # Hold constants e,j,r equal to base, solve new turning points
    Z,B,kap,W,S=setup(d)
    P=S*(orig.e**2-(W**4+orig.r)**2)-(orig.j*W)**2
    l=brentq(P,-1,0,xtol=1e-15);u=brentq(P,0,1,xtol=1e-15)
    D,rem=divmod(P,(Z-l)*(u-Z))
    def tau(t):
        z=(u+l+(u-l)*cos(t))/2
        return B(z)*(W(z)**4+orig.r)/sqrt(D(z))
    def phi(t):
        z=(u+l+(u-l)*cos(t))/2
        return orig.j*W(z)*B(z)/(S(z)*sqrt(D(z)))
    return [d,W(u),W(l),integral(tau),integral(phi)/(2*pi)]
def direct(m):
    # Integrate the deformed Hamiltonian in t. Independent variable and
    # state differ from the regularized quadrature and first derivative solver.
    from scipy.integrate import solve_ivp
    d=m.d;r=m.r;j=m.j;kap=m.kap;k=m.k0
    def fun(t,X):
        chi,p=X[:2];z=cos(chi);s=sin(chi)
        R=s*(1+d*s*s);Rp=z*(1+3*d*s*s)
        a=1-kap*z*(1+d-d*z*z/3);ap=kap*R;A=a**4+r
        P=p*p+(j/R)**2;H=sqrt(A*A+a*a*P)
        # Minimal field in y=v/a, w=a^2 y' variables.
        return [a*a*p/H,(-4*A*a**3*ap-a*ap*P+a*a*j*j*Rp/R**3)/H,
                a*a*j/(R*R*H),a*A/H,A/H,
                A*X[6]/(a*a*H),-A*k*k*a*a*X[5]/H,
                A*X[8]/(a*a*H),-A*k*k*a*a*X[7]/H]
    def event(t,X):return X[1]
    event.direction=1;event.terminal=4
    sol=solve_ivp(fun,(0,60*(1+sqrt(r))),[np.arccos(m.u),0,0,0,0,1,0,0,1],events=event,method='DOP853',rtol=1.8e-13,atol=2e-15)
    assert sol.success and len(sol.t_events[0])==4
    v=sol.y_events[0]
    err=[abs(v[3,2]-4*pi),abs(v[1,3]-m.tau),abs(v[1,4]-m.T),abs(v[1,5]+v[1,8]-np.trace(m.M(1)))]
    assert max(err)<1e-7
    return err
if __name__=='__main__':
    from kararlilik import radius
    fieldcheck()
    ds=[-.01,0,.01,.025,.05,.08]
    print('fixed constants',*[free(d) for d in ds],sep='\n')
    table('serbest','delta amin amax Ttau turn',[free(d) for d in ds])
    print('numerical thresholds',brentq(lambda d: Model(d,0.).turn-2/3,-.025,0),brentq(lambda d:limit(d)-2/3,.04,.08))
    print('F bound threshold',brentq(lambda d:1-6*d-.5/(1+2*d/3),0,.12))
    rows=[]
    for d in ds:
        row=[d,1-6*d-.5/(1+2*d/3),Model(d,0).turn,Model(d,orig.r).turn,limit(d)]
        if row[2]<2/3<row[4]:
            m=tune(d)
            row.extend([m.r,m.e,m.j,m.tau,m.T,m.turn,radius(np.trace(m.M(1))),*m.edges(1),*direct(m)])
        else:row+=['']*13
        print(*row)
        rows.append(row)
    table('bicim','delta F_pole rho0 rho_old_r rho_inf rstar e j Ttau Teta rho lambda alpha_low alpha_high err_phi3 err_tau err_eta err_trace',rows)
