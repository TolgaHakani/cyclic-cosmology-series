"""H84. Analytic decision law and paired rank experiment. No observational data."""
from common import *
from numpy.polynomial.legendre import leggauss
from functools import lru_cache
from scipy.special import roots_legendre
c=.30; g=.8; size=.05
def accur(t,l):return .5+.5*g*t**l
def threshold(r,s,l):
    x=(s/r)**l
    return ((1-x)/(x*(1-g*g*(r*s)**l)))**(1/l)
def xlow(r,l):return 1/(1+np.sqrt(1-g*g*r**(2*l)))
def gain(r,s,t,l):
    a=accur(r,l);b=accur(s,l);d=accur(t,l)
    return np.maximum(0,(1-a)*b*d-a*(1-b)*(1-d))
def power_design(q):
    v=np.arange(1,20001)
    cut=binom.isf(size,v,.5).astype(int)+1
    powr=binom.sf(cut-1,v,q)
    if max(powr)<.8: return ('','','','')
    h=np.flatnonzero(powr>=.8)[0]
    m,k=int(v[h]),int(cut[h])
    assert binom.sf(k-1,m,.5)<=size<binom.sf(k-2,m,.5)
    return m,k,binom.sf(k-1,m,.5),powr[h]
@lru_cache(None)
def gauss(m):return roots_legendre(m)
def integral(l=1,theta=2,m=256):
    # Transform x=(S/R)^l, interval [xlow,1], then x=1-(1-xlow)y^l
    # for l>1, replace y^l by y^(l/2) to smooth the rank integrand.
    z,h=gauss(m);h=h/2;z=(z+1)/2
    r=(c**theta+(1-c**theta)*z[:,None])**(1/theta)
    x0=xlow(r,l);pe=np.sum(h[:,None]*(1-x0**(theta/l)))
    p=max(1,l/2) if theta==2 else max(2,l)
    d=(1-x0)*z**p
    x=1-d
    W=h[:,None]*h*theta/l*x**(theta/l-1)*(1-x0)*p*z**(p-1)
    assert abs(W.sum()-pe)<2e-10
    vpow=d/(x*(1-g*g*x*r**(2*l)))
    A=vpow**(theta/l)
    def av(y):return (W*y).sum()
    # mean (V^l-b^l)+, with V distributed as Beta(theta,1)
    scale=g*r**l*x*(1-g*g*x*r**(2*l))/4
    d0=scale*(theta/(theta+l)*(1-A*vpow)-vpow*(1-A))
    # threshold-only reselection multiplies the density above b by 1+A.
    d1=d0*(1+A)
    dmax=scale*(2*theta/(2*theta+l)*(1-A*A*vpow)-vpow*(1-A*A))
    q=.5+.5*av(A*(1-A))/pe
    return [pe, av(1-A),av(1-A*A),av(d0),av(d1),av(dmax),q]
