"""New reconstructed 6D Einstein-sigma static prolate spheroid branch.
Axisymmetric scalar linear spectrum only; not time-dependent stability."""
import numpy as np
from scipy.special import roots_legendre
from scipy.linalg import eig
from pathlib import Path
import sys
from dinamik import basis,solve as oldsolve
def geom(z,c,ep):
 h=np.sqrt(1-z*z);R=h;L=np.sqrt(c*c-(c*c-1)*z*z)
 if c==1: integ=z;half=1.
 else:
  k=np.sqrt(c*c-1)
  def integ0(z):return (z*np.sqrt(c*c-k*k*z*z)+c*c/k*np.arcsin(k*z/c))/2
  integ=integ0(z);half=integ0(1.)
 kap=ep/half;W=1-kap*integ
 A=kap*R/W;D=z/(L*R)
 K=c*c/L**4;Kp=-4*c*c*(c*c-1)*h*z/L**7
 Ap=A*(D-A)
 F=K-2*A*D+3*A*A
 Fp=Kp+2*A*K+2*A*A*D+6*A*Ap
 V=-4*A*D-6*A*A
 Lchi=(c*c-1)*h*z/L
 return W,A,D,K,F,Fp,V,L,Lchi
def mats(z,N,c,ep,alt=False):
 W,A,D,K,F,Fp,V,L,Lchi=geom(z,c,ep)
 p,p1,p2,s,s1,s2=basis(z,N,alt)
 p2=p2/L**2-p1*Lchi/L**3;s2=s2/L**2-s1*Lchi/L**3
 p1=p1/L;s1=s1/L
 u=-p+s;u1=-p1+s1;v=-p-s;v1=-p1-s1;v2=-p2-s2
 xi=(-3*p1-v1+(3*A+D)*u+(A-D)*v)/F
 ext=-p2-(8*A+D)*p1-A*(v1-u1)-V*u-2*A*F*xi
 az=-v2-(2*D+4*A)*v1-D*(4*p1-u1)-2*u*(F+V/2)-(Fp+2*(D+A)*F)*xi+2*F*v
 return ext,-ext-az,p/W**2,s/W**2
def solve(N,c,ep,alt=False):
 if alt:
  z=np.cos(np.pi*(np.arange(N+1)+.5)/(N+1))[:,None];z2=np.cos(np.pi*(np.arange(N-1)+.5)/(N-1))[:,None]
  A,_,B,_=mats(z,N,c,ep,True);_,C,_,D=mats(z2,N,c,ep,True)
 else:
  z,w=roots_legendre(3*N+12);z=z[:,None];X,Y,P,S=mats(z,N,c,ep)
  M=P[:,:N+1].T*w;Q=S[:,N+1:].T*w
  A=M@X;B=M@P;C=Q@Y;D=Q@S
 L=eig(np.vstack((A,C)),np.vstack((B,D)),right=False);return L[np.argsort(L.real)]
if __name__=='__main__':
 z=np.linspace(-1+1e-10,1-1e-10,20001)
 for c in [1,2,4,8]:
  for ep in [0,.05,.2]:
   W,A,D,K,F,Fp,V,L,Lchi=geom(z,c,ep)
   print('c,ep',c,ep,'F min',F.min(),'Fmax',F.max(),'K contrast',c**4,'W',W.min(),W.max(),flush=True)
   if F.min()<=0:continue
   for N in [20,40,80,120]:
    a=solve(N,c,ep);bb=solve(N,c,ep,True)
    print('  N',N,'Galerkin',a[:4],'collocation',bb[:4],flush=True)
 print('sphere equivalence',np.max(abs(solve(30,1,.2)[:8]-oldsolve(30,0,.2)[0][:8])),flush=True)
