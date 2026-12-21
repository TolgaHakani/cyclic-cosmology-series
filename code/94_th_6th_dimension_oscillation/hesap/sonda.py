"""Test brane in a linear metric wave. No brane source or O(Q^2) field solution."""
import numpy as np
from math import cos,sin,sqrt,exp,acos,pi
from scipy.integrate import solve_ivp
from saat import *
from numpy.polynomial import chebyshev as ch
def calc(nu,N=32,setup_only=False,res=2001):
    d,g,T,P,m=get(nu,N)
    q={1:3,4:9}[nu]
    L,U=solve(N,d);x=U[:,0].real
    z=np.cos((np.arange(61)+.5)*np.pi/61)[:,None]
    w=mode(z,N,d,.2,x)
    vals=np.stack([w[0],w[3],w[5]],axis=1)
    coef=ch.chebfit(z.ravel(),vals,N)
    Z=np.linspace(-1,1,res)
    coef*=np.sign(np.mean(w[3]))/np.max(abs(ch.chebval(Z,coef)))
    # build piecewise compact low-degree approximation of the three smooth functions
    from scipy.interpolate import CubicSpline
    f=CubicSpline(Z,ch.chebval(Z,coef).T)
    kappa=m.kap; om=2*pi/P
    def evolve(eps,chi0,j,periods=1,rtol=3e-12,sign=None,method="DOP853"):
        def fun(t,Z):
            chi,p,phi=Z;z=cos(chi);s=sin(chi)
            R=s*(1+d*s*s);Rp=z*(1+3*d*s*s)
            W=1-kappa*z*(1+d-d*z*z/3)
            Q=eps*cos(om*t) if sign is None else eps*sin(om*t)
            ext=1. if sign is None else exp(sign*eps*hprime*t)
            a,u,v=f(z);a1,u1,v1=-s*f(z,1)
            X=W*exp(a*Q); xa=kappa*R/W+a1*Q
            D=X*X*exp(-2*u*Q);E=X*X*exp(-2*v*Q)/(R*R)
            B=((ext*X)**4+m.r)/ext
            H=sqrt(B*B+D*p*p+E*j*j)
            return D*p/H,(-4*B*ext**3*X**4*xa-D*(xa-u1*Q)*p**2-E*(xa-v1*Q-Rp/R)*j*j)/H,E*j/H
        sol=solve_ivp(fun,[0,q*T*periods],[chi0,0,0],rtol=rtol,atol=rtol*.003,method=method)
        assert sol.success
        return sol.y[:,-1]-[chi0,0,2*pi*q*2/3*periods]
    x0=acos(m.u);j=m.j;rows=[]
    from hiz import calc as data
    hprime=data(24,d=d,amp=1.e-3)[4]*1000
    if setup_only:return evolve,x0,j,q,T,d
    drift=[]
    for b in [1.e-4,5.e-5,2.5e-5,1.25e-5]:
        for sign in [-1,0,1]:
            v=evolve(b,x0,j,sign=sign)
            wt=exp(sign*b*hprime*q*T)
            z=cos(x0+v[0])
            scale=wt*(1-kappa*z*(1+d-d*z*z/3))/(1-kappa*m.u*(1+d-d*m.u**2/3))
            drift.append([nu,b,sign,hprime,*v,scale-1,(scale-1)/b])
    table('dal'+str(nu),'geom_cycles eps sign Hs_by_eps chi_err p_err phi_err scale_diff scale_slope',drift)
    for b in [0.,1e-3,5e-4,2.5e-4,1.25e-4]:
        plus=evolve(b,x0,j);minus=evolve(-b,x0,j)
        h=(plus-minus)/(2*b) if b else np.zeros(3)
        print('initial',nu,b,plus,h,flush=True)
        rows.append([nu,b,*plus,*minus,*h])
    # linear retuning delta chi0, delta j at fixed Q phase and r,
    # solving p_chi=0 and azimuthal return to first order in epsilon.
    eps=1.e-6
    jac=np.stack([(evolve(0.,x0+eps,j)-evolve(0.,x0-eps,j))/(2*eps),
                  (evolve(0.,x0,j+eps)-evolve(0.,x0,j-eps))/(2*eps)],axis=1)
    slope=(evolve(eps,x0,j)-evolve(-eps,x0,j))/(2*eps)
    move=np.linalg.solve(jac[1:],-slope[1:])
    print('slope, shift, condition',slope,move,np.linalg.cond(jac[1:]),flush=True)
    adjusted=[]
    for b in [1.e-3,5e-4,2.5e-4,1.25e-4]:
        change=evolve(b,x0+b*move[0],j+b*move[1])
        adjusted.append([nu,b,*move,*change,max(abs(change))])
        print('adjusted',nu,b,change,flush=True)
    return rows,adjusted
if __name__=='__main__':
    a,b=calc(1)
    c,d=calc(4)
    table('zorlama','geom_cycles eps chi_err p_err phi_err minus_chi minus_p minus_phi deriv_chi deriv_p deriv_phi',a+c)
    table('ayarlama','geom_cycles eps dchi0 dj residual_chi residual_p residual_phi max_abs',b+d)
