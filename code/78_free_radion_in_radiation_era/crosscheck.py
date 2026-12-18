"""Independent identities for the restricted variation and pulse transport."""
import sympy as sp
import numpy as np
from scipy.integrate import solve_ivp, quad
from scipy.optimize import brentq
from pathlib import Path
import csv
P=Path(__file__).resolve().parent
q,f,d,s,u,A,V,L=sp.symbols('q Phi dPhi s s_z A V L')
# Extrinsic curvature numerators. A=d log a/dz, u=ds/dz
t=A-q*d/2-3*u
x=A-q*d/2+u
def adm(t,x):return (t+3*x)**2-t*t-3*x*x
shear=sp.simplify((adm(t,x)-adm(t.subs(u,0),x.subs(u,0)))*sp.exp(-3*f*q))
assert sp.simplify(shear.diff(q).subs(q,0)-36*f*u**2)==0
# Trace-reversed residual E^A_B=R^A_B-...; vary inverse metric.
rt,rx,rz=sp.symbols('rt rx rz')
trace=rt+3*rx+rz
assert sp.expand(rt+3*rx-2*rz-trace*(4-2)/2)==-3*rz
assert sp.simplify((sp.exp(f*q)*sp.exp(-f*q/2)**2))==1
# Homogeneous four-dimensional kinetic ADM, L=H+ds/dt,V=dQ/dt
kin=-6*(L-f*V/2)**2-6*(L-f*V/2)*f*V
assert sp.expand(kin+6*L**2)==sp.Rational(3,2)*f**2*V**2
print('ADM shear, trace reversal, time kinetic cancellation: OK')
# Direct nonlinear flight time ratio in the test metric with amplitude +/-eta.
for row in list(csv.DictReader((P/'out/geometry.csv').open()))[:4]:
    r,D,l=map(float,[row['r'],row['D'],row['lambda0']])
    mu=np.sqrt(l)
    target=complex(float(row['Treal']),float(row['Timag']))
    def B(x):return np.cosh(x)+r*np.sinh(x)
    def fly(eta,phase):
        def rhs(x,y):
            f,v,t,Y=y
            U=mu*t+phase
            b=B(x)
            e=np.exp(1.5*eta*b*b*f*np.cos(U))
            return v,(2-l)*f-v*(np.sinh(x)+r*np.cosh(x))/b,e,-1.5*e*eta*b*b*f*mu*np.sin(U)
        sol=solve_ivp(rhs,[0,D],[1,-l/100,0,0],method='DOP853',rtol=3e-13,atol=1e-15)
        assert sol.success
        f,v,t,Y=sol.y[:,-1]
        return Y+.5*eta*(np.cos(phase)-B(D)**2*f*np.cos(mu*t+phase))
    def deriv(p):
        def cd(e):return (fly(e,p)-fly(-e,p))/(2*e)
        return (4*cd(.0005)-cd(.001))/3
    err=abs(deriv(0)-1j*deriv(np.pi/2)-target)
    assert err<1e-9
    print('r',r,'pulse error',err)
