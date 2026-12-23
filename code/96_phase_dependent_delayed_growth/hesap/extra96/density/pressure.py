"""Instantaneous flux-free pressure reconstruction. Profiles have already been corrected.
The pressure solves the radial ODE. The time equation defines the density
derivative. Power fixes one free scalar per source. Test all 32 virtual works
separately, with both pressure constants free for a least-squares lower bound.
No assertion of a local matter action or a solution of the evolution equations.
Run after density.py. IX root supplied as the only command line argument.
"""
from pathlib import Path
import os,sys,csv
for key in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):os.environ[key]='1'
import numpy as np
from scipy.special import roots_legendre
ix=Path(sys.argv[1]).resolve()
here=Path(__file__).resolve().parent
sys.path.insert(0,str(ix/'h96d_balance'))
from balance import Ground
with (here/'density.csv').open() as f: info={(r['run'],int(r['tau'])):r for r in csv.DictReader(f)}
rows=[]
for tag,degree,n in [('k32',150,384),('k32fine',196,512)]:
 b=Ground(s=.5,k=32,N=degree,n=n)
 m=b.f.m; w=m.w
 Y=np.load(here/('profiles_'+tag+'.npz'))['Y']
 arc=np.load(ix/'h96f_32/audit'/(tag+'.npz'))['Y24']
 z,wz=roots_legendre(n);assert max(abs(z-m.z))<1e-13
 # Antiderivative of the global interpolant on Gauss-Legendre nodes,
 # with zero value at z=-1. z=cos(chi); d ell/dz=-J/sin(chi).
 V=np.polynomial.legendre.legvander(z,n)
 ints=np.empty((n,n));ints[:,0]=z+1
 ints[:,1:]=(V[:,2:]-V[:,:-2])/(2*np.arange(1,n)+1)
 interp=(np.arange(n)+.5)[:,None]*V[:,:n].T*wz[None,:]
 I=ints@interp
 assert max(abs(I@(1+z)-.5*(1+z)**2))<1e-10
 B=m.H[0];op=B.T*w[None,:]
 for j,y in enumerate(arc):
  rec=info[(tag,24*j)]
  r,L,offset,alpha=[float(rec[k]) for k in ('r','L','common','factor')]
  q=b.q+y[1:33]; v=alpha*y[34:]; H=y[33]
  N=m.W*np.exp(B@q);A=N**2; pt=B@v
  nz=-(m.A+m.H[1]@q)*m.L/np.sqrt(1-z**2)
  D=w@(pt/A)
  W=.5*(np.hypot(Y[j],1e-4)+Y[j])+offset
  targets=[r*b.g,L*b.l]
  total=targets[0]+targets[1];basis=2*op@(1/A)
  forces=[];bal=[];out=dict(run=tag,tau=24*j,D=D)
  for name,source,c,targ,h in zip(['r','L'],[W,Y[j]-W],[3,4],targets,[H,0.]):
   P0=-c*(I@(A*source*nz))/A
   F0=op@(c*source+2*P0)
   forces.append(F0)
   target=targ@v
   C=(target-v@F0)/(2*D) if j else 0.
   if j:assert D!=0.
   P=P0+C/A
   power=w@((c*source+2*P)*pt)
   F=op@(c*source+2*P)
   assert np.linalg.norm(F-(F0+C*basis))<1.e-12
   assert abs((w@(-h*source+(c*source+2*P)*pt))-(-h*(r if name=='r' else L)+target))<1.e-16
   bal.append(F)
   out.update({name+'_C':C,name+'_err':abs(power-target),name+'_max_beta':max(abs(P/source)),name+'_power':target})
  fbase=sum(forces)
  Copt=(total-fbase)@basis/(basis@basis)
  residual=fbase+Copt*basis-total
  assert abs(residual@basis)<1.e-15
  minrel=np.linalg.norm(residual)/np.linalg.norm(total)
  powrel=np.linalg.norm(sum(bal)-total)/np.linalg.norm(total)
  assert minrel<=powrel+1.e-11
  out.update(dict(force_norm=np.linalg.norm(total),best_C=Copt,minrel=minrel,chosen_rel=powrel))
  rows.append(out)
 stats=[a for a in rows if a['run']==tag and a['tau']>0]
 print(tag,len(stats))
 for a in [stats[26],stats[48]]:print({k:float(v) for k,v in a.items() if k!='run'})
 for key in ['D','r_err','L_err','r_max_beta','L_max_beta','minrel','chosen_rel']:
  print(key,min(abs(a[key]) for a in stats),max(abs(a[key]) for a in stats))
with (here/'pressure.csv').open('w') as f:
 wr=csv.DictWriter(f,fieldnames=list(rows[0]));wr.writeheader();wr.writerows(rows)

