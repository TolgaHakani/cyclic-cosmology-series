# sinama59.py -- tests of the representation W=(T^3/S)^(1/4), K = K0 + c X^a Y^b (a=-gamma/3, b=gamma)
import sympy as sp, numpy as np
S,Sb,T,Tb,c,g=sp.symbols('S Sb T Tb c gamma')
X=S+Sb; Y=T+Tb
K=-sp.log(X)-3*sp.log(Y)+c*X**(-g/3)*Y**g
W=S**sp.Rational(-1,4)*T**sp.Rational(3,4); Wb=Sb**sp.Rational(-1,4)*Tb**sp.Rational(3,4)
f=[S,T]; fb=[Sb,Tb]
G=sp.Matrix(2,2,lambda i,j: sp.diff(K,f[i],fb[j])); Gi=G.inv()
D=[sp.diff(W,x)+sp.diff(K,x)*W for x in f]; Db=[sp.diff(Wb,x)+sp.diff(K,x)*Wb for x in fb]
V=sp.exp(K)*(sum(Gi[j,i]*D[i]*Db[j] for i in range(2) for j in range(2))-3*W*Wb)
eG0=sp.exp(-sp.log(X)-3*sp.log(Y))*W*Wb
Vf=sp.lambdify((S,Sb,T,Tb,c,g),V,'mpmath'); Ef=sp.lambdify((S,Sb,T,Tb),eG0,'mpmath'); Gf=sp.lambdify((S,Sb,T,Tb,c,g),G,'mpmath')
import mpmath as mp
mp.mp.dps=30
def Vr(s,sig,t,tau,cc,gg): 
    return mp.re(Vf(mp.mpc(s,sig),mp.mpc(s,-sig),mp.mpc(t,tau),mp.mpc(t,-tau),cc,gg))
def eG(s,t): return mp.re(Ef(s,s,t,t))
gam=0.05
print("1) exact in c on the real slice: V/e^G0 against first order -(gamma/2) u, u=c X^a Y^b (gamma=%.2f)"%gam)
s0,t0=mp.mpf(200),mp.mpf(8)
Z=(2*s0)**(-gam/3)*(2*t0)**gam
for u in (1e-3,1e-2,1e-1,0.5):
    cc=u/Z; r=Vr(s0,0,t0,0,cc,gam)/eG(s0,t0)
    print("   u=%-6g exact=%+.6e first order=%+.6e ratio=%.4f"%(u,r,-gam*u/2,r/(-gam*u/2)))
print("   sign for c<0:",mp.nstr(Vr(s0,0,t0,0,-0.01/Z,gam)/eG(s0,t0),6))
print("2) field-space metric change at u=0.01: G_SS X^2, G_TT Y^2/3, G_ST X Y")
cc=0.01/Z; M=Gf(s0,s0,t0,t0,cc,gam)
print("   ",mp.nstr(M[0,0]*(2*s0)**2,8),mp.nstr(M[1,1]*(2*t0)**2/3,8),mp.nstr(M[0,1]*4*s0*t0,6))
print("3) axions: V/e^G0 off the real slice (c=0 and u=0.01)")
for (sg,ta) in [(0,0),(0.01,0),(0.1,0),(1,0),(0,0.01),(0,0.1),(0,1)]:
    v0=Vr(s0,sg*s0,t0,ta*t0,0,gam)/eG(s0,t0); v1=Vr(s0,sg*s0,t0,ta*t0,cc,gam)/eG(s0,t0)
    print("   sigma/s=%-5g tau/t=%-5g  c=0: %+.5e   u=0.01: %+.5e"%(sg,ta,v0,v1))
print("4) axion masses at the real slice (canonical fields sigma/(sqrt2 s), sqrt(3/2) tau/t), in units of e^G0 and of |V|")
h=mp.mpf('1e-6')
for u in (0.0,0.01):
    cc=u/Z; v=Vr(s0,0,t0,0,cc,gam)
    ms=(Vr(s0,h*s0,t0,0,cc,gam)-v)/( (h/mp.sqrt(2))**2 )*2/2   # V = v + (1/2) m^2 phi^2, phi=h/sqrt2
    ms=2*(Vr(s0,h*s0,t0,0,cc,gam)-v)/((h/mp.sqrt(2))**2)
    mt=2*(Vr(s0,0,t0,h*t0,cc,gam)-v)/((h*mp.sqrt(1.5))**2)
    print("   u=%-5g m2_sigma/e^G0=%+.4f  m2_tau/e^G0=%+.4f"%(u,ms/eG(s0,t0),mt/eG(s0,t0)), ("  m2_sigma/|V|=%+.1f"%(ms/abs(v)) if u>0 else ""))
print("5) analytic c=0 form: V/e^G0 = 1 + (5/4) x - (9/4) y, x=s^2/|S|^2, y=t^2/|T|^2")
for (sg,ta) in [(0.3,0.0),(0.0,0.7),(0.5,0.5)]:
    x=1/(1+sg**2); y=1/(1+ta**2)
    num=Vr(s0,sg*s0,t0,ta*t0,0,gam)/eG(s0,t0)
    # e^G0 off-slice carries |W|^2 change: (x^(1/4)) (y^(-3/4))
    print("   num=%+.6f  formula=%+.6f"%(num,(1+1.25*x-2.25*y)*x**0.25*y**-0.75))
