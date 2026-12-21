"""Reduced model, Planck units. Parameters determined from the lowest
axisymmetric internal mode. shoot returns (T, background interpolant, K3).
fl evolves four independent initial conditions, reconstructing Psi from
00 (default) or evolving it with 0i (indep). g3 and g4 use ozkuvvet.py
rounded values. 'sec' is an unused optional alternative to constant slopes.
No files are modified upon import."""
import numpy as np
from numpy import pi,sin,cos,exp,sqrt
from scipy.special import roots_legendre
from dinamik import bg,solve,mode
from scipy.linalg import lstsq
d=.025; ep=.2
def setup(n=22,kr=10.):
 global x,z,h,R,W,A,D,F,V,Fp,K,U,w,M,t,N,E1,lam,kappa,mu,k3,amp,base,mm,qt,ct,st
 N=n;M=2*n+7; x=(np.arange(M)+.5)*pi/M; z=cos(x); h=sin(x)
 R,W,A,D,F,V,Fp,K=[y.ravel() for y in bg(z[:,None],d,ep)][1:]; kappa=ep/(1+2*d/3)
 i=np.arange(n+1)
 B=cos(x[:,None]*i); B1=-i*sin(x[:,None]*i); B2=-i**2*B
 C=sin(x[:,None]*i); C1=i*B; C2=-i**2*C
 L0,Y0=solve(40,d,ep)
 lam=L0[0].real; y=Y0[:,0].real
 D0=mode(np.array([[-1+1e-10],[1-1e-10]]),40,d,ep,y)
 y=y*np.sign(D0[3].mean())/max(np.max(abs(D0[k])) for k in (0,3,5))
 p,_,_,u,_,v,_,_,xi,_=mode(z[:,None],40,d,ep,y)
 U=np.zeros((5,3,M,5*n+5))
 def put(a,b,l,func):
  for j,P in enumerate(func): U[a,j,:,b:b+P.shape[1]]=P
 for a in range(3):put(a,a*(n+1),0,[B,B1,B2])
 U[3]=U[2]
 put(3,3*(n+1),0,[h[:,None]**2*B[:,:n-1],(2*h*z)[:,None]*B[:,:n-1]+h[:,None]**2*B1[:,:n-1],(2*(z*z-h*h))[:,None]*B[:,:n-1]+(4*h*z)[:,None]*B1[:,:n-1]+h[:,None]**2*B2[:,:n-1]])
 put(4,4*n+2,0,[Q[:,1:] for Q in [C,C1,C2]])
 E1=np.zeros(5*n+5)
 for a,P in enumerate([p,p,u]):E1[a*(n+1):(a+1)*(n+1)]=np.linalg.lstsq(B,P,rcond=None)[0]
 E1[3*(n+1):4*n+2]=np.linalg.lstsq(h[:,None]**2*B[:,:n-1],v-u,rcond=None)[0];E1[4*n+2:-3]=np.linalg.lstsq(C[:,1:],xi,rcond=None)[0]
 w=(np.where(i%2==0,2/(1.-i*i+(i==1)),0)*np.where(i==0,1,2))@B.T/M
 w=w*R/h*W**2; w/=w.sum()
 mm=w@(2*p*p+u*u+v*v+F*xi*xi);mu=mm*lam/6;k3=kr*mu
 base=E1*0;base[-3:]=[k3,(6*k3-9*mu)/(w@W),(-3*k3+6*mu)/(w@W**2)]
 t=(np.arange(12)+.5)[:,None]*2*pi/12
def form(X,i):
 a=(U@X)
 return np.array([a[:,0],a[:,1],a[:,2],a[:,0]*0,a[:,0]*0,a[:,0]*0])[:,:,None,:]*cos(i*t)+np.array([0*a[:,0],0*a[:,0],0*a[:,0],a[:,0],0*a[:,0],a[:,1]])[:,:,None,:]*(-i*sin(i*t))+np.array([0*a[:,0],0*a[:,0],0*a[:,0],0*a[:,0],a[:,0],0*a[:,0]])[:,:,None,:]*(-i*i*cos(i*t))

import scipy.optimize as so
from scipy.integrate import solve_ivp
setup(36,10)
Pr=(U[1,0]@E1)/sqrt(mm)
g=w@(W*Pr)/(w@W)
gl=2*w@(W**2*Pr)/(w@(W**2))
g2=w@(W*Pr**2)/(w@W)
gl2=4*w@(W**2*Pr**2)/(w@(W**2))
print('g,gl,gg2,gl2',g,gl,g2,gl2)
ma=sqrt(lam)
Amp=.001*sqrt(mm);m0=mu*1.e-6
def shoot(b=0.,c=0.,kr=10,amp=Amp,sec=False,method="DOP853",tol=2.e-13,detail=True):
 M0=lam*amp**2/6;K=kr*M0
 dg=(g2-g*g) if sec else 0;dgL=(gl2-gl**2) if sec else 0
 def const(l):
  L=l*M0
  return L, 3*K-(.5*lam*amp**2+b*amp**3/3+c*amp**4/4+L*exp(gl*amp+.5*dgL*amp**2))
 def props(a,q,L,ci):
  j=g+dg*q;l=gl+dgL*q
  r=ci*exp(g*(q-amp)+.5*dg*(q*q-amp*amp))/a
  vL=L*exp(gl*q+.5*dgL*q*q)
  V=.5*lam*q*q+b*q**3/3+c*q**4/4+vL
  D=((lam+(b+c*q)*q)*q+vL*l)+r*j
  Dp=(lam+2*b*q+3*c*q*q+vL*(l*l+dgL))+r*(j*j+dg)
  return V,r,D,Dp,j
 def sh(z,long=False):
  L,ci=const(z[0])
  def rhs(t,y):
   a,H,q,v=y
   V,r,D,Dp,j=props(a,q,L,ci)
   return H*a,K/a**2-(v*v+r/3)/2,v,-3*H*v-D
  T=z[1]*2*pi/ma
  sol=solve_ivp(rhs,[0,T if long else T/2],[1.,0.,amp,0.],method=method,rtol=tol,atol=tol*np.array([1.,M0,abs(amp),ma*abs(amp)]),dense_output=long)
  if long:return sol,T,L,ci
  return [sol.y[1,-1]/M0,sol.y[3,-1]/amp/ma]
 out=so.root(sh,[-3*kr+6,1/np.sqrt(1+.75*c*amp**2/lam)],tol=1.e-12)
 sol,T,L,ci=sh(out.x,True)
 def bg4(ti):
  a,H,q,v=sol.sol(ti)
  V,r,D,Dp,j=props(a,q,L,ci)
  return a,H,q,v,V,r,D,Dp,j
 check=np.linspace(0,T,201)
 a,H,q,v,V,r,_,_,_=bg4(check)
 if detail:print('B',kr, 'am',amp,'T',T,'alpha',((2*pi/T/ma)-1)/(amp**2/mm),'L,c',L/M0,ci/M0,'sys',np.max(abs(3*H**2+3*K/a**2-v*v/2-V-r))/M0,'return',np.max(abs((sol.y[:,-1]-sol.y[:,0])/[1,M0,amp,amp])))
 return T,bg4,K

def fl(par,ell,beta=1/32,method='DOP853',tol=2.e-12,indep=False,more=False):
 T,bg4,K=par
 k=ell*(ell+2)*K;d=k-3*K;ct=24*beta
 def sys(t,y,ini=False):
  a,H,q,v,V,r,D,Dp,j=bg4(t)
  f=k/a**2;dd=d/a**2
  # EQ y: δq, δqdot, k*sigma, k*sigmadot, psi
  Q,Y,S,B=y[:4]
  Z=(v*Q+r*B/(3*f))/2; sh=2*ct*r/(3*f)
  P0=(-v*Y-(D)*Q+(r/3-v*v*sh)*S-6*H*Z)/(2*dd+r-v*v)
  if ini:return P0
  P=y[4] if indep else P0
  Phi=P-sh*S; Pt=Z-H*Phi; Ft=Pt-sh*(B+(H+j*v)*S)
  return np.array([Y,-3*H*Y-(f+Dp)*Q+v*(Ft+3*Pt)-2*Phi*D-j*r/3*(3*P-S),B,
   -(4*H+j*v)*B+f*(Phi-2/3*(3*P-S)+j*Q)-4/3*ct*dd*S]+([Pt] if indep else []))
 X=np.eye(4)
 if indep:X=np.vstack((X,sys(0,X,True)))
 def rhs(t,y): return sys(t,y.reshape(-1,4)).ravel()
 sol=solve_ivp(rhs,[0,T],X.ravel(),method=method,rtol=tol,atol=tol*.03)
 J=sol.y[:,-1].reshape(-1,4);Z=J[:4];eig=np.linalg.eigvals(Z);mx=max(abs(eig))
 if more: print('mode',ell,mx,'det',np.linalg.det(Z),'eig',eig,'constr',np.max(abs(sys(T,Z,True)-J[-1])) if indep else '-')
 return mx, Z

bb=-.17487752094; cc=.10803143365
def shootN(a=1,kr=10,**kw):return shoot(bb,cc,kr=kr,amp=Amp*a,detail=False,**kw)

