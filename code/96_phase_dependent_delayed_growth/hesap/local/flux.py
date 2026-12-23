"""Harmonic time. Local 6D model with two separately conserved, flux-carrying sources.
No instantaneous pressure reconstruction, no exchange, no mean used in the local RHS.
p here includes the exterior expansion relative to its initial normalization.
"""
import os
from evolve import World,geom,rk4,dump,base,np,sys,Path,time,dct,dst,idct,idst
class Flux(World):
 def __init__(self,n=384,beta=1/3,tag='k32'):
  tmp=World(n,tag=tag);self.__dict__.update(tmp.__dict__)
  self.lam=float(os.environ.get('H96_LAM','0.125'))
  self.beta=beta
  self.ww=np.array([-2/3,-1])[:,None]
  p,s,y,vp,vs,vy,Y=tmp.v0[:-5].reshape(7,n)
  self.theta=theta=float(os.environ.get('H96_MIX','0'))
  wall=self.r0+theta*(Y-self.w@Y)
  assert min(wall)>0 and max(Y-wall)<0
  v=np.zeros(12*n+4)
  v[:-4].reshape(12,n)[:]=p,s-p,-s-p,y,vp,vs,vs,vy,wall,Y-wall,vp,vp
  self.v0=v
  self.i0=self.w@Y
  self.Einit=self.rhs(0,v,detail=True)['Ei']
 def post(self,state,h):
  if self.filter==0:return
  n=self.n
  z=state[:-4].reshape(12,n)
  e1=[0,1,2,4,5,6,8,9];o1=[3,7,10,11]
  z[e1]+=idct(dct(z[e1])*np.expm1(-self.filter*h*n*(self.k/n)**32))
  z[o1]+=idst(dst(z[o1])*np.expm1(-self.filter*h*n*(self.m/n)**32))
 def rhs(self,t,state,detail=False):
  n=self.n;out=np.empty_like(state)
  g=state[:-4].reshape(12,n);og=out[:-4].reshape(12,n)
  p,u,v,y,vp,vu,vv,vf=g[:8];Y=g[8:10];M=g[10:12]
  k=self.k0; beta=self.beta; w=self.ww
  J,R,W,D=self.J,self.R,self.W,self.D
  x=p+.5*(u+v);xd=vp+.5*(vu+vv)
  N2=W**2*np.exp(2*(3*p+u+v))
  U=W**2*np.exp(2*(3*p+v))
  cy=np.cos(y);sy=np.sin(y);sn=R*cy+self.z*sy;cs=self.z*cy-R*sy
  jf,_,_,_,_,F,Ff,V,Vf=geom(sn,cs)
  B=F*jf*jf; Bf=Ff*jf*jf+126*F*sn*cs
  pc,pcc=self.even(g[:3])
  py,uy,vy=pc/J
  pyy,uyy,vyy=(pcc-self.jp*J*pc)/(J*J)
  al=self.A+py;d=D+vy
  ap=self.AD-self.A**2+pyy
  eta=al+2*py+uy+vy;ep=ap+2*pyy+uyy+vyy
  yc,ycc=self.odd(y)
  fy=(1+yc)/J;fyy=(ycc-self.jp*J*(1+yc))/(J*J)
  Kb=self.K-2*D*vy-vy*vy-vyy+uy*d
  kin1=U*B*fy*fy;kin2=N2*np.exp(-2*v)*F*(sn/R)**2
  exterior=U*(ap+(d-uy+3*al+eta)*al)-2*k*np.exp(4*x)
  mer=U*(-Kb+3*(ap-uy*al+al*al)+ep-uy*eta+eta*eta)
  azi=U*(-Kb+3*d*al+d*eta)
  shared=.5*N2*V
  si=shared+.25*((1-3*w+2*beta)*Y).sum(axis=0)
  og[:4]=g[4:8]
  og[4]=exterior+shared+.25*((1+w-2*beta)*Y).sum(axis=0)
  og[5]=mer+si+kin1;og[6]=azi+si+kin2
  og[7]=U*(fyy+(eta+3*al+d-uy)*fy)+.5*Bf/B*(U*fy**2-vf**2)-N2/B*(Vf+.5*np.exp(-2*v)*(Ff*sn*sn+2*F*sn*cs)/(R*R))
  # M = N exp(u) j, where j is positive in the direction of increasing ell.
  UM=U*M
  fluxdiv=self.odd(UM)[0]/J+(2*self.A+D)*UM
  local=(3*(1-w)*vp+(1-beta)*(vu+vv))*Y
  og[8:10]=local-fluxdiv
  og[10:12]=-beta*self.deriv(Y)/J-((1-beta)*eta+3*(beta-w)*al)*Y
  # Independent quadratures driven by the local solution; no feedback.
  h=self.w@xd;av=self.w@x
  out[-4:-2]=local@self.w
  out[-2]=np.exp(3*av)
  R5=U*(Kb-3*(ap+(d-uy)*al)-6*al*al)
  Vpot=.5*(kin1+kin2)+N2*V-R5
  E=2*(.5*(vu+vv))**2+(.5*(vu-vv))**2+.5*B*vf**2+Vpot
  Q=3*(xd**2+k*np.exp(4*x))-E-Y.sum(axis=0)
  og[4:7]+=self.lam*Q
  vymean=self.w@((xd-h)**2)
  deltaK=k*(self.w@(np.expm1(4*(x-av))-4*(x-av)))*np.exp(4*av)
  T=(vu+vv)**2+.5*(vu-vv)**2+B*vf**2
  cov_volume=((3*(1-w)*(xd-h)-.5*(1-3*w+2*beta)*(vu+vv))*Y).sum(axis=0)
  out[-1]=np.exp(-6*av)*(3*h*(self.w@T-6*vymean-2*deltaK)+self.w@cov_volume)
  if not detail:return out
  norm=lambda xx:np.sqrt(self.w@(xx*xx))
  R5=U*(Kb-3*(ap+(d-uy)*al)-6*al*al)
  Vpot=.5*(kin1+kin2)+N2*V-R5
  E=2*(.5*(vu+vv))**2+(.5*(vu-vv))**2+.5*B*vf**2+Vpot
  Q=3*(xd**2+k*np.exp(4*x))-E-Y.sum(axis=0)
  CM=-self.deriv(3*vp+vv)/J+eta*(3*vp+vv)+3*al*(vu-vp)+d*(vu-vv)-B*fy*vf+M.sum(axis=0)
  vVar=self.w@((xd-h)**2)
  vCurv=k*self.w@(np.expm1(4*(x-av))-4*(x-av))*np.exp(4*av)
  Naive=3*(h*h+k*np.exp(4*av))-self.w@E-self.w@Y.sum(axis=0)
  mexp=np.exp(-6*av)
  xi=.5*(vu+vv);Yav=Y@self.w
  covid=(3*(1-w)*Y*(xd-h))@self.w
  inner=(-(1-3*w+2*beta)*Y*xi)@self.w
  diff=Yav-np.array([self.r0,self.i0-self.r0])-state[-4:-2]
  qflow=2*np.sqrt(U)*abs(M)/(np.maximum(abs(Y),1e-28)*(1+beta))
  T=4*xi**2+.5*(vu-vv)**2+B*vf**2
  acc=self.w@(og[4]+.5*(og[5]+og[6]))-3*h*h
  acc_ref=3*vVar+k*(self.w@np.exp(4*x))-.5*(self.w@(T+((1+w)*Y).sum(axis=0)))
  Ei=mexp*(self.w@E-3*vVar-3*vCurv)
  return dict(t=t,Ei=Ei,total_balance=Ei-getattr(self,'Einit',Ei)+state[-1],accdiff=mexp*(acc-acc_ref),acc=mexp*acc,TV=self.w@T,tau0=t/self.period,tE=state[-2],x=av,bratio=np.exp(av),H=h*np.exp(-3*av),
    r=Yav[0],L=Yav[1],rE=mexp*Yav[0],LE=mexp*Yav[1],min_r=Y[0].min(),max_L=Y[1].max(),
    Hconstraint=norm(Q),Mconstraint=norm(CM),H_max=abs(Q).max(),M_max=abs(CM).max(),
    disp_x=norm(x-av),vVar=vVar,vCurv=vCurv,c4_naive=mexp*Naive,c4=mexp*(Naive+3*(vVar+vCurv)),
    E=self.w@E,area=self.aW@np.exp(u+v),min_df=(1+yc).min(),
    r_balance=diff[0],L_balance=diff[1],r_cov=covid[0],L_cov=covid[1],r_inner=inner[0],L_inner=inner[1],
    r_flux=norm(np.sqrt(U)*M[0]),L_flux=norm(np.sqrt(U)*M[1]),max_qr=qflow[0].max(),max_qL=qflow[1].max(),
    r_fluxdiv=self.w@fluxdiv[0],L_fluxdiv=self.w@fluxdiv[1],p_rms=norm(p),s_rms=norm((u-v)/2),dy_rms=norm(y),
    poles=(abs(dct(u-v)[::2].sum()-.5*dct(u-v)[0])+abs(dct(u-v)[1::2].sum()))/n)
if __name__=='__main__':
 n,beta,T,h,tag,label,save=sys.argv[1:8]
 n=int(n);W=Flux(n,float(beta),tag)
 rows=[];st=time.monotonic()
 for info,y in rk4(W,float(T),float(h),int(save)):
  rows.append(info)
  if len(rows)==1 or len(rows)%16==0:
   print(label,len(rows),*[f'{k}={info[k]:.5g}' for k in ('t','Hconstraint','Mconstraint','max_L','min_r','bratio','poles','max_qr','max_qL')],round(time.monotonic()-st,2),flush=True)
 dest=Path(label)
 dump(dest.with_suffix('.csv'),rows)
 np.savez_compressed(dest.with_suffix('.npz'),last=y)
 print('end',label,rows[-1],round(time.monotonic()-st,2),flush=True)

