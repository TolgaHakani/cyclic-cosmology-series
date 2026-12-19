"""Finite-g endpoint phase and flat-response tail diagnostics. No change to the bound."""
import spectrum as sp
import numpy as np
from scipy.integrate import quad
from scipy.special import zeta
from math import pi,sqrt,atan
sp.N=256
ph=[];tail=[]
for r in (1,2,5,10):
    modes,_,z=sp.compute(r,560)
    D=z['D'];g=sp.g
    p=lambda u:(np.sinh(u)+r*np.cosh(u))/(np.cosh(u)+r*np.sinh(u))
    vp=quad(lambda u:2.5-0.25*p(u)**2,0,D)[0]/2
    for n in (31,127,255):
        m=modes[n]['mu']
        angle=m*D-(n-1)*pi
        edge=atan(m/(m*m/g-r/2))+atan(m/(m*m/g+p(D)/2))
        assert abs(angle-edge-vp/m)<.0001
        ph.append(dict(r=r,n=n,mu=m,shift=angle,edge_only=2*g/m,bulk=vp/m,leading=(2*g+vp)/m,atan_plus_bulk=edge+vp/m))
    beta=modes[0]['mu']
    c=1e-4*beta*4*g*g*z['I']/(D*sp.w**1.5)*z['Tas']*(D/pi)**5
    def flat(a):
        return abs(a['T']*a['q'])*1e-4*beta/np.hypot(a['mu'],beta)
    finite=sum(map(flat,modes[32:]))
    bound=next(float(a['tail']) for a in sp.csv.DictReader(open(sp.OUT/'totals.csv')) if int(a['r'])==r and float(a['rate'])==1)
    tail.append(dict(r=r,coefficient=c,leading_32=c*zeta(5,31),flat_32_to_255=finite,leading_256=c*zeta(5,255),estimate=finite+c*zeta(5,255),bound=bound))
sp.write('phase',ph);sp.write('tailcheck',tail)
