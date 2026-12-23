"""Local 6D Hamiltonian constraint at 24-period samples. Requires compiled IX force.so.
The zero-flux case allows independent scalar speed and a common rescaling of
internal rates only on each nonstationary time slice. No evolution implied.
"""
from pathlib import Path
import sys,os,csv
for k in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):os.environ[k]='1'
import numpy as np
here=Path(__file__).resolve().parent
ix=Path(sys.argv[1]).resolve()
sys.path.insert(0,str(ix/'h96d_balance'))
from balance import Ground,Flow,Closed
from ellipsoid import geom
out=[]
shapes=[]
def calc(tag,degree,n):
 b=Ground(s=.5,k=32,N=degree,n=n)
 large=tag.startswith('full64')
 if large:
  c=Closed(Flow(k=64,N=degree,n=n),2,.01)
  m=c.f.m
  arc=np.load(here.parent/'long64'/(tag+'.npz'))
  Y=arc['Y24']
  assert len(Y)==(45 if 'z' in tag else 51) or '--partial' in sys.argv
 else:
  m=b.f.m
  Y=np.load(ix/'h96f_32/audit'/(tag+'.npz'))['Y24']
 w=m.w;assert abs(sum(w)-1)<1.e-12
 rms=lambda x:np.sqrt(w@(x*x))
 for i,y in enumerate(Y):
  tau=i*24
  if large:
   q=y[1:65];v=y[66:];H=y[65]
   U,_,_,G,_,_=c.f.evaluate(q,v)
   kin=v@G@v;r=b.D*np.exp(c.g@q-y[0]);L=b.La*np.exp(c.l@q);curv=b.K*np.exp(-2*y[0])
   cf=3*(H**2+curv)-U-.5*kin-r-L
   assert abs(cf-arc['C'][int(tau)])<1e-15
  else:
   q=b.q+y[1:33];v=y[34:];H=y[33]
   U,_,_,G,_,_,kin,r,L,curv,_,_=b.props(y)
   cf=b.constraint(y)
  p,dp,ddp,u,du,nu,dnu,ddnu,X,dX=m.H@q
  pt,dpt,_,ut,_,nut,dnut,_,Xt,_=m.H@v
  st=(ut-nut)/2
  f=np.arccos(m.z)+X/m.L
  df=(1+dX-X*m.Lchi/m.L**2)/m.L
  ft=Xt/m.L
  _,_,_,_,F,_,V,J,_=geom(np.cos(f),8.,.2)
  B=F*J**2;A=B*df;assert A.min()>.14
  lapse=m.W*np.exp(p);alpha=m.A+dp;d=m.D+dnu
  ap=m.A*(m.D-m.A)+ddp
  P=m.K-2*m.D*dnu-dnu**2-ddnu+du*d
  R5=np.exp(-2*u)*(P-3*(ap+(d-du)*alpha)-6*alpha**2)
  sigma=.5*F*(np.exp(-2*u)*(J*df)**2+np.exp(-2*nu)*(np.sin(f)/m.R)**2)+V
  chi=-3*dpt-dnut+(3*ut+nut)*alpha+(ut-nut)*d
  fd=chi/A
  de=.5*(w@(B*(fd**2-ft**2)))
  factor=np.sqrt((kin+2*cf)/(kin+2*de)) if i else 1.
  cm=factor*chi-A*(factor*fd)
  assert abs(cm).max()<1.e-13
  # Weighted energy density required by the local Hamiltonian condition
  Ereq=lapse**2*(R5-sigma)+3*(H*H+curv)-factor**2*(2*pt**2+st**2+.5*B*fd**2)
  avg=w@Ereq
  # Raw quadrature excludes the tiny constant/linear reference subtractions
  # of U and metric calibration of the time integrator.
  meanerr=avg-(r+L)
  raw=lapse**2*(R5-sigma)+3*(H*H+curv)-(2*pt**2+st**2+.5*B*ft**2)
  implied=cf+U+w@(lapse**2*(R5-sigma))+.5*kin-w@(2*pt**2+st**2+.5*B*ft**2)
  assert abs(w@raw-r-L-implied)<5.e-16
  assert abs(meanerr-(implied-cf+(1-factor**2)*(.5*kin-w@(2*pt**2+st**2+.5*B*ft**2))))<1.e-15
  # Two trial density lifts and unrestricted best fit in a larger span
  lref=L*m.W**2/(w@(m.W**2))
  ref=r*m.W/(w@m.W)+lref
  Z=np.column_stack([np.ones(n),m.W,m.W**2])
  weight=np.sqrt(w)
  coeff,_,rank,svals=np.linalg.lstsq(weight[:,None]*Z,weight*Ereq,rcond=None)
  assert rank==3
  residual=Ereq-Z@coeff
  assert abs((residual*w)@Z).max()<1.e-12
  assert rms(residual)<=rms(Ereq-ref)+1.e-15
  # Positive and negative redshifted sources with prescribed effective means.
  # Use smooth positive/negative parts and do not shift the local target.
  delta=1.e-4
  slack=-L-w@np.maximum(-Ereq,0.)
  uplus=.5*(np.hypot(Ereq,delta)+Ereq)
  uminus=.5*(np.hypot(Ereq,delta)-Ereq)
  offset=-L-w@uminus
  wall=uplus+offset;neg=-uminus-offset
  err=np.max(abs(wall+neg-Ereq))
  assert min(offset,wall.min(),min(-neg))>0
  assert max(err,abs(w@wall-r),abs(w@neg-L))<1.e-12
  shapes.append(Ereq)
  out.append(dict(run=tag,r=r,L=L,slack=slack,common=offset,wmin=wall.min(),lmax=neg.max(),err_local=err,err_wall=abs(w@wall-r),err_negative=abs(w@neg-L),tau=tau,factor=factor,mean=avg,effective=r+L,mean_abs_error=abs(meanerr),
    rms_Ereq=rms(Ereq),neg_weight=w@(Ereq<0),wallmin=min(Ereq-lref),neg_wall_weight=w@(Ereq<lref),rms_wall_negative=rms(np.minimum(0,Ereq-lref)),E_min=min(Ereq),E_max=max(Ereq),rms_uniform=rms(Ereq-(r+L)),rms_ref=rms(Ereq-ref),
    rms_fit=rms(residual),fraction_fit_residual=rms(residual)/rms(Ereq),condition=svals[0]/svals[-1],peak_CM=max(abs(cm/lapse))))
  if i in [27,49] and not large:
    print(out[-1]);np.savez_compressed(here/(tag+('_648' if i==27 else '')+'.npz'),chi=np.arccos(m.z),W=m.W,w=w,req=Ereq,reference=ref,projected=Z@coeff,mean=r+L,lref=lref,wall=wall,neg=neg,factor=factor,raw=raw)
 if not tag.startswith('full64'):
  np.savez_compressed(here/('profiles_'+tag+'.npz'),Y=np.array(shapes[-51:]),w=w,z=m.z,W=m.W)
big='--full64' in sys.argv
for params in ([('full64_'+s,150,384) for s in ['k32','k32matched','z0_03920','z1_04220']] if big else [('k32',150,384),('k32fine',196,512)]):calc(*params)
for k in ('slack','common','err_local','err_wall','err_negative','mean_abs_error','rms_Ereq','rms_fit','fraction_fit_residual','condition','peak_CM'):
 print(k,min(x[k] for x in out),max(x[k] for x in out))
with (here/('density64.csv' if big else 'density.csv')).open('w') as f:
 w=csv.DictWriter(f,fieldnames=list(out[0]));w.writeheader();w.writerows(out)
