"""Axisymmetric Einstein–sigma equations. The five log/field deviations are
N, P, U, C, Y. Harmonics in time, cosines in chi except for sin(chi)
regularity of Y and sin(chi)^2 regularity of C-U. solveH uses all
Ricci equations, momentum and sigma; cncoef extracts Taylor coefficients.
Run yuksek.py for refinement and independent-grid substitution."""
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

def eq(a,pars,om):
 k,cw,L=pars
 (n,p,u,v,y),(nr,pr,ur,vr,yr),(nrr,prr,urr,vrr,yrr),(nt,pt,ut,vt,yt),(ntt,ptt,utt,vtt,ytt),(_,ptr,_,vtr,_)=a
 nr=nr+A; pr=pr+A; yr=1+yr;cr=D+vr
 ap=A*(D-A);nrr=nrr+ap;prr=prr+ap
 kh=sin(x+y);kz=cos(x+y);rb=kh*(1+d*kh**2);wb=1-kappa*kz*(1+d-d*kz**2/3)
 db=kz*(1+3*d*kh**2)/rb;ab=kappa*rb/wb
 kb=(1-6*d+9*d*kh**2)/(1+d*kh**2)
 fb=kb-2*ab*db+3*ab**2;vb=-4*ab*db-6*ab**2
 g=(2*d*kh*kz*(8+6*d)/(1+d*kh**2)**2+2*ab*kb+2*ab**2*db+6*ab**2*(db-ab))/(2*fb)
 r2=(rb/R)**2*exp(-2*v)
 B=exp(-2*u);J=om*exp(-2*n)/W**2;Z=(vb+L)/2+cw*exp(-p)/W/4
 C2=-K+vrr+2*D*vr+vr**2
 H=ut+3*pt+vt-nt;G=nr+3*pr+cr-ur
 tt=J*(utt+ut*(ut-nt)+3*(ptt+pt*(pt-nt))+vtt+vt*(vt-nt)+fb*yt**2)-B*(nrr+nr*G)-Z
 pp=J*(ptt+pt*H)-B*(prr+pr*G)-Z+2*k*exp(-2*p)/W**2-cw*exp(-p)/W/3
 uu=J*(utt+ut*H)-B*(nrr+nr**2+3*(prr+pr**2)+C2-ur*(nr+3*pr+cr)+fb*yr**2)-Z
 vv=J*(vtt+vt*H)-B*(C2+cr*(nr+3*pr-ur))-Z-fb*r2
 ty=-3*(ptr+pt*(pr-nr)-ut*pr)-(vtr+vt*(cr-nr)-ut*cr)-fb*yt*yr
 sy=J*(ytt+yt*H+g*yt**2)-B*(yrr+yr*G+g*yr**2)+(db+g)*r2+4*ab
 return np.array([tt,pp,uu,vv,ty,sy])
def harmonic(f,j):
 return ((2 if j else 1)*np.mean(f*np.where(np.arange(6)[:,None,None]==4,-sin(j*t),cos(j*t)),axis=1)).ravel()
def solveH(j,S,gauge=0):
 n=N
 I=np.eye(E1.size)
 if j:
  cols=np.vstack((I[:n+1]+I[n+1:2*(n+1)],I[2*(n+1):-3]))
  extra=[]
  if j==1: extra=[harmonic(eq(form(1j*E1*1e-15,1),np.zeros(3),lam+1).imag*1e15,1)-harmonic(eq(form(1j*E1*1e-15,1),np.zeros(3),lam).imag*1e15,1)]
 else:
  cols=np.vstack((I[:3*(n+1)],I[4*n+2:-3],I[-2:]))
  extra=[]
 L=np.array([harmonic(eq(form(X*1e-20j,j),X[-3:]*1e-20j,lam).imag*1e20,j) for X in cols]+extra).T
 rhs=-harmonic(S,j)
 if not j:
  u=U[:,0]@cols.T
  gmat=np.array([w@(u[0]+u[2]),w@(u[1]-u[0]),(h*w)@u[4]])
  L=np.vstack([L,gmat]); rhs=np.r_[rhs,[0.,0.,0.]]
 if j==1:
  L=np.vstack([L,np.r_[w@(U[1,0]@cols.T),0.]]);rhs=np.r_[rhs,0.]
 fac=np.linalg.norm(L,axis=0)
 sol,rr,rk,s=lstsq(L/fac,rhs,cond=1.e-12)
 sol/=fac
 res=(L@sol-rhs)[:6*M].reshape(6,M)
 if abs(res).max()>1.e-6:print('harm',j,'rank',rk,L.shape[1],'err',abs(res).max(axis=1),'size',abs(sol).max())
 return sol[:len(cols)]@cols, (sol[-1] if j==1 else 0.)
def cncoef(a,par,os,degr,r=.05,pts=16):
 out=0.
 for f in r*exp(2j*pi*np.arange(pts)/pts):
  aa=sum([(f**j)*aa for j,aa in a.items()]);pa=sum([(f**j)*pa for j,pa in par.items()])
  om=sum([(f**j)*om for j,om in os.items()])
  out+=eq(aa,pa,om)/(f**degr)
 return out.real/pts
def advance(n=24,kr=10,r=.05,order=5,checks=True):
 global t
 setup(n,kr);t=(np.arange(2*order+4)+.5)[:,None]*pi*2/(2*order+4)
 os={0:lam};a={1:form(E1,1)};par={2:base[-3:].copy()};cf={(1,1):E1}
 for j in range(2,order+1):
  S=cncoef(a,par,os,j,r)
  a[j]=0.
  for i in range(j%2,j+1,2):
   X,ds=solveH(i,S)
   if i==0:par[j]=par.get(j,0)+X[-3:]
   if i==1:os[j-1]=ds
   a[j]+=form(X,i)
   cf[j,i]=X
  if checks:print(j,'max',abs(a[j][0]).max(),'par',par.get(j),'omega2',os.get(j-1))
 if checks:
  for ep0 in [.04,.02,.01,.005]:
   Z=np.sum([a[j]*ep0**j for j in a],axis=0)
   P=sum([par[j]*ep0**j for j in par])
   m=sum([os[j]*ep0**j for j in os])
   print('res',ep0,abs(eq(Z,P,m)).max())
 nu2=os[2]/(2*lam)
 e1=np.array([1+0*np.arange(n+1),(-1.)**np.arange(n+1)])
 poles=nu2-e1@cf[2,0][:n+1]-(e1@E1[:n+1])**2/4
 print('freq',n,kr,r,order,nu2,os.get(4,0)/(2*lam)-.5*nu2**2, 'poles',poles)
 return os,a,par,cf

