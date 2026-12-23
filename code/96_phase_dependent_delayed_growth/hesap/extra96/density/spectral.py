"""Fit each coarse slice. Reuse its coefficients on the independently evolved fine grid."""
from pathlib import Path
import os,csv
for k in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):os.environ[k]='1'
import numpy as np
d=Path(__file__).parent
x,y=[np.load(d/('profiles_'+s+'.npz')) for s in ('k32','k32fine')]
def v(a,n):return np.polynomial.legendre.legvander(a['z'],n)
rows=[]
def assess(P,Pf,name,n):
 Y=x['Y'].T; F=y['Y'].T; root=np.sqrt(x['w'][:,None])
 c,_,rank,s=np.linalg.lstsq(P*root,Y*root,rcond=None)
 assert rank==P.shape[1]
 train=P@c-Y;test=Pf@c-F
 rel=lambda w,r,f:np.sqrt((w@(r*r))/(w@(f*f)))
 r0=rel(x['w'],train,Y)
 r1=rel(y['w'],test,F)
 rinf=np.max(abs(test),axis=0)/np.max(abs(F),axis=0)
 for i in range(len(r1)):
  rows.append(dict(basis=name,degree=n,tau=i*24,coarse=r0[i],transfer=r1[i],transfer_max=rinf[i],max_abs_error=np.max(abs(test[:,i])),condition=s[0]/s[-1]))
 print(name,n,*(f'{u:.6g}' for u in (max(r0),max(r1),max(rinf),max(abs(test).ravel()),s[0]/s[-1])), int(sum(r1>.01)),int(sum(rinf>.01)))
def warp(a):return np.stack([np.ones(len(a['W'])),a['W'],a['W']**2],axis=1)
assess(warp(x),warp(y),'W',2)
for n in [2,4,8,16,32,48,64,80,96,112,128,144,160,192,224,256,288,320]:
 assess(v(x,n),v(y,n),'Legendre',n)
with (d/'spectral.csv').open('w') as f:
 w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
