"""H96 short-time axisymmetric numerical evolution. All times in physical units.
Inputs k32 or k32fine NPZ from seed.py. No refit or projection after t=0.
"""
import sys,os,csv,time
from pathlib import Path
for key in ['OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS']:os.environ[key]='1'
import numpy as np
from scipy.fft import dct,dst,idct,idst
from numpy.polynomial import legendre as le
base=Path(__file__).resolve().parent
cap=.4/(1+64/np.sqrt(63)*np.arcsin(np.sqrt(63)/8))
def geom(s,c):
 j=np.sqrt(1+63*s*s)
 W=1-.5*cap*(c*j+64/np.sqrt(63)*np.arcsin(np.sqrt(63)*c/8))
 A=cap*s/W;K=64/j**4;AD=cap*c/(j*W)
 F=K-2*AD+3*A*A
 Ff=-4*64*63*s*c/j**6+j*(2*A*K+2*A*AD+6*A*(AD-A*A))
 V=-4*AD-6*A*A
 Vf=j*(4*A*K+4*A*AD-12*A*(AD-A*A))
 return j,W,A,K,AD,F,Ff,V,Vf
def shift_left(x):
 y=np.empty_like(x);y[...,:-1]=x[...,1:];y[...,-1]=0;return y
def shift_right(x):
 y=np.empty_like(x);y[...,1:]=x[...,:-1];y[...,0]=0;return y
class World:
 def __init__(self,n=384,lam=.5,eta=0.,tag='k32',control=False):
  self.filter=float(os.environ.get('H96_FILTER','0'))
  self.tag=tag;self.lam=lam;self.eta=eta;self.n=n;self.control=control
  self.k=k=np.arange(n,dtype=float);self.m=k+1
  self.chi=chi=(k+.5)*np.pi/n;self.R=R=np.sin(chi);self.z=z=np.cos(chi)
  J,W,A,K,AD,F,*_=geom(R,z)
  self.J=J;self.W=W;self.A=A;self.D=z/(J*R);self.K=K;self.AD=AD
  self.jp=63*z*R/J**3
  # Integral in z from even trigonometric coefficients (Fejer I).
  wt=np.zeros(n);wt[::2]=2/(1-k[::2]**2);wt[0]*=.5
  w=dct(wt,type=3) # k=0 term should equal twice wt[0]
  w+=wt[0]
  w*=J*W**2;self.w=w/w.sum()
  assert abs(self.w.sum()-1)<5e-15 and self.w.min()>0
  with np.load(base/(tag+'.npz')) as dat:
   r,L,C,self.period,self.a0=dat['params'];co=dat['coeff']
  N=len(co)//2
  U=co[:N+1];l=np.arange(N-1)
  Z=le.legder(np.r_[0.,0.,4*co[N+1:]/((l+3)*(l+4))],2)
  p=le.legval(z,U);pz=le.legval(z,le.legder(U))
  S=le.legval(z,Z);Sz=le.legval(z,le.legder(Z))
  s=R**2*S
  y=R*(2*pz-R**2*Sz+4*z*S+(cap*J/W)*(-4*p+2*s))/(F*J**2)
  if control:
   self.a0=1.5;C=.00075/self.a0**2;r=.006/self.a0;L=-.003
   p*=0;s*=0;y*=0
  self.k0=C;self.r0=r;self.L0=L
  v=np.zeros(7*n+5)
  v[:n]=p;v[n:2*n]=s;v[2*n:3*n]=y;v[-3]=r
  v[6*n:7*n]=self.rhs(0,v,initial=True)
  self.v0=v;self.p0=p;self.w1=self.w@W;self.w2=self.w@(W*W)
  self.aW=self.w/W**2;self.aW/=self.aW.sum()
  self.E0=self.rhs(0,v,detail=True)['E']
 def post(self,state,h):
  if self.filter==0:return
  n=self.n
  z=state[:-5].reshape(7,n)
  block=z[[0,1,3,4,6]]
  odd=z[[2,5]]
  z[[0,1,3,4,6]]+=idct(dct(block)*np.expm1(-self.filter*h*n*(self.k/n)**32))
  z[[2,5]]+=idst(dst(odd)*np.expm1(-self.filter*h*n*(self.m/n)**32))
 def even(self,y):
  c=dct(y)
  return -idst(shift_left(c*self.k)), -idct(c*(self.k**2))
 def deriv(self,y):
  return -idst(shift_left(dct(y)*self.k))
 def odd(self,y):
  c=dst(y)
  return idct(shift_right(c*self.m)),-idst(c*self.m**2)
 def Jop(self,Y,alpha,N2):
  return idct(shift_right(dst(Y*N2*alpha*self.J)/self.m))/N2
 def rhs(self,t,state,initial=False,detail=False):
  n=self.n; out=np.empty_like(state);w=self.w
  p,s,y,vp,vs,vf,Y=state[:-5].reshape(7,n)
  b,H,r,Iwork,Idrag=state[-5:]
  u=s-p;nu=-s-p
  J,R,W,D=self.J,self.R,self.W,self.D
  N2=W**2*np.exp(2*p);e=np.exp(-2*u);U=N2*e
  cy=np.cos(y);sy0=np.sin(y);sn=R*cy+self.z*sy0;cs=self.z*cy-R*sy0
  jf,wf,af,kf,adf,F,Ff,V,Vf=geom(sn,cs)
  B=F*jf*jf; Bf=Ff*jf*jf+126*F*sn*cs
  T=4*vp*vp+2*vs*vs+B*vf*vf
  Tbar=w@T
  k=self.k0*np.exp(-2*b)
  hd=k-.5*Tbar-r/6
  Yr=r-3*(T-Tbar)
  X=4*Y-Yr
  (pc,sc),(pcc,scc)=self.even(state[:2*n].reshape(2,n))
  py,sy=pc/J,sc/J
  pyy=(pcc-self.jp*J*pc)/(J*J)
  syy=(scc-self.jp*J*sc)/(J*J)
  uy=sy-py;ny=-py-sy;nyy=-pyy-syy
  al=self.A+py;d=D+ny
  ap=self.AD-self.A**2+pyy
  yc,ycc=self.odd(y)
  fy=(1+yc)/J;fyy=(ycc-self.jp*J*(1+yc))/(J*J)
  Kb=self.K-2*D*ny-ny*ny-nyy+uy*d
  R5=U*(Kb-3*(ap+(d-uy)*al)-6*al*al)
  kin1=U*B*fy*fy;kin2=N2*np.exp(-2*nu)*F*(sn/R)**2
  rho=.5*(kin1+kin2)+N2*V
  required=R5-rho+3*(H**2+k)-.5*T
  if initial:return required
  C=required-Y # N^2 times physical Hamilton residual
  Xbar=w@X
  JX,Jr=self.Jop(np.stack((X-Xbar,3*(Yr-r))),al,N2)
  ia=1/N2;den=w@ia
  # Two pressure prescriptions. eta=0 is the zero mean work coefficient.
  # eta=1 is mean internal pressure = minus mean energy in each species.
  goal=-.5*(1-self.eta)*(w@X)-self.eta*(w@Y)
  P=-.5*Xbar+JX+(goal+.5*Xbar-w@JX)*ia/den
  Pr=-1.5*r+Jr+(.5*self.eta*r-w@Jr)*ia/den
  Z=X+2*P;Zr=3*Yr+2*Pr
  work=w@(Z*vp)
  rd=-H*r+w@(Zr*vp)
  Yd=-H*Yr+Z*vp
  A=U*(ap+(d-uy)*al+4*al**2)
  pd=A+.5*(N2*V-P)-1.5*(hd+k+2*H*H)-.25*T-3*H*vp-.5*self.lam*C
  sd=.5*(kin1-kin2)+2*U*(ap+(al-uy-d)*al)-3*H*vs
  fd=U*(fyy+(4*al+d-uy)*fy)+.5*Bf/B*(U*fy**2-vf**2)-3*H*vf-N2/B*(Vf+.5*np.exp(-2*nu)*(Ff*sn*sn+2*F*sn*cs)/(R*R))
  out[:-5].reshape(7,n)[:]=vp,vs,vf,pd,sd,fd,Yd
  out[-5:]=H,hd,rd,work,3*H*Tbar
  if not detail:return out
  norm=lambda x:np.sqrt(w@(x*x))
  M=self.deriv(-2*vp+vs)/J-4*al*vp+2*(al+d)*vs-B*fy*vf
  Vpot=w@(rho-U*(Kb-4*(ap+(d-uy)*al)-10*al**2))
  E=Vpot+.5*Tbar
  result=dict(t=t,tau=t/self.period,bratio=np.exp(b),H=H,r=r,L=w@Y-r,T=Tbar,E=E,
      Wdot=work,work=Iwork,drag=Idrag,meanY=w@Y,min_r=Yr.min(),max_L=(Y-Yr).max(),
      Hconstraint=norm(C),Mconstraint=norm(M),H_max=abs(C).max(),M_max=abs(M).max(),
      c4=3*(H*H+k)-w@Y-E, area=self.aW@np.exp(-2*p),min_df=(1+yc).min(),
      p_rms=norm(p),s_rms=norm(s),dy_rms=norm(y),pd_rms=norm(pd),sd_rms=norm(sd),fd_rms=norm(fd),
      rad_rms=norm(self.deriv(P)/J+al*Z),rms_Y=norm(Y),poles=max(abs(dct(s)[::2].sum()-.5*dct(s)[0])+abs(dct(s)[1::2].sum()),0)/n)
  if hasattr(self,'E0'):
   oldr=self.r0*np.exp(w@(W*(p-self.p0))/self.w1-b)
   oldL=self.L0*np.exp(2*(w@(W*W*(p-self.p0)))/self.w2)
   oldwork=oldr*(w@(W*vp))/self.w1+2*oldL*(w@(W*W*vp))/self.w2
   Td=8*vp*pd+4*vs*sd+Bf*vf**3+2*B*vf*fd
   I=rd-3*(Td-w@Td)+H*Yr-Zr*vp
   result.update(balance=E-self.E0+Iwork+Idrag,
       r_oldgap=r-oldr,L_oldgap=(w@Y-r)-oldL,work_oldgap=work-oldwork,
       transfer=norm(I),mean_transfer=w@I,integral_direct=3*(H*H+k)-E-oldr-oldL)
  if self.control:
   om=np.sqrt(.001);aref=1+.5*np.cos(om*t)
   result.update(error_a=abs(self.a0*np.exp(b)-aref),error_H=abs(H+.5*om*np.sin(om*t)/aref))
  return result
def dump(path,rows):
 with Path(path).open('w',newline='') as f:
  obj=csv.DictWriter(f,fieldnames=list(rows[0]));obj.writeheader();obj.writerows(rows)
def rk4(W,T,h,save_steps=8,limit=1.):
 y=W.v0.copy();steps=int(round(T/h));assert abs(T-steps*h)<1e-10
 rhs=W.rhs
 for j in range(steps+1):
  t=j*h
  if j%save_steps==0 or j==steps:
   info=rhs(t,y,detail=True)
   if not np.isfinite(y).all() or max(info['p_rms'],info['s_rms'],info['dy_rms'])>limit:raise ValueError('invalid solution',t)
   yield info,y.copy()
  if j==steps:break
  a=rhs(t,y)
  c=rhs(t+h/2,y+.5*h*a)
  d=rhs(t+h/2,y+.5*h*c)
  g=rhs(t+h,y+h*d)
  y+=h/6*(a+2*c+2*d+g)
  W.post(y,h)
if __name__=='__main__':
 n,lam,eta,T,h,tag,label,control,save=sys.argv[1:10]
 n=int(n);W=World(n,float(lam),float(eta),tag,int(control))
 rows=[];st=time.monotonic()
 for info,y in rk4(W,float(T),float(h),int(save)):
  rows.append(info)
  if len(rows)==1 or len(rows)%16==0:
   print(label,len(rows),*[f'{k}={info[k]:.5g}' for k in ('t','Hconstraint','Mconstraint','max_L','balance','poles','r','T')],round(time.monotonic()-st,2),flush=True)
 dest=Path(label)
 dump(dest.with_suffix('.csv'),rows)
 np.savez_compressed(dest.with_suffix('.npz'),last=y)
 print('end',label,rows[-1],round(time.monotonic()-st,2),flush=True)

