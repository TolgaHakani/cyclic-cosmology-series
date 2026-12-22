"""Broad phase screen through order six and certificate for the truncated model.
No bare-phase cutoff is used for the main screen. All net indices up to order six
are enumerated; retaining angular-forbidden candidates is conservative.
"""
from pathlib import Path
from itertools import combinations_with_replacement,islice
import numpy as np
from scipy.optimize import linprog
from fractions import Fraction
from math import lcm
import csv
here=Path(__file__).resolve().parent
base=here.parent/'output/H95_Grup_Denetimi/test95'
if not base.exists():base=here/'H95_Grup_Denetimi/test95'
z=np.load(base/'angles14.npz')
phase,sig,T,alpha=z['phase'],z['sig'].astype(int),float(z['T']),z['alpha']
m=len(phase); ell=(np.arange(m)+1)//2*2
# net index r of monomial z^a zbar^b. Conjugates +/-r are equivalent.
rows=[]
for deg in range(1,7):
 it=combinations_with_replacement(range(2*m),deg)
 while (chunk:=list(islice(it,30000))):
  x=np.array(chunk)
  mask=x[:,0]<m
  for i in range(deg):
   for j in range(i):mask&=(x[:,i]-x[:,j]!=m)
  x=x[mask]
  r=np.zeros((len(x),m),dtype=np.int8)
  for j in range(deg):
   np.add.at(r,(np.arange(len(x)),x[:,j]%m),np.where(x[:,j]<m,1,-1))
  first=np.argmax(r!=0,axis=1); keep=r[np.arange(len(x)),first]>0
  r=r[keep];x=x[keep]
  tri=2*np.max(ell[x%m],axis=1)<=np.sum(ell[x%m],axis=1)
  d=r@phase; B=r@alpha*T; A=r*sig
  # Include every candidate even those failing the high-order angular rule.
  rows.extend(zip(A.tolist(),r.tolist(),d.tolist(),B.tolist(),([deg]*len(r)), (tri|(deg<5)).tolist()))
A,r,d,B,p,angular=map(np.asarray,zip(*rows))
perm=np.argsort(np.abs(d));A,r,d,B,p,angular=(x[perm] for x in (A,r,d,B,p,angular))
print('all net indices',len(A),'legacy angular & phase',sum(angular&(2*abs(np.sin(d/2))<.005)))
def ix(S,e,mask):
 lo=d+S*np.minimum(0,B.min(axis=1));hi=d+S*np.maximum(0,B.max(axis=1))
 # exact intersection with any 2pi phase band
 return np.flatnonzero(mask&(np.ceil((lo-e)/(2*np.pi))<=np.floor((hi+e)/(2*np.pi))))
def opt(ids):
 M=A[ids]
 sol=linprog(np.r_[np.zeros(m),1],A_eq=np.c_[M,np.zeros(len(M))],b_eq=np.zeros(len(M)),
  A_ub=np.c_[np.eye(m),-np.ones(m)],b_ub=np.zeros(m),bounds=[(1,None)]*(m+1),method='highs')
 if not sol.success:return None
 w=[Fraction(float(v)).limit_denominator(100000) for v in sol.x[:-1]]
 den=lcm(*(v.denominator for v in w));w=np.array([int(v*den) for v in w],dtype=np.int64)
 assert np.all(w>0) and np.all(M@w==0)
 return w
masks={'legacy':angular&(2*abs(np.sin(d/2))<.005),'angular_full':angular,'all':np.ones(len(A),dtype=bool)}
for name,mask in masks.items():
 for S in [1e-10,1e-9,1e-8]:
  for e in [1e-6,1e-5]:
   ids=ix(S,e,mask);w=opt(ids)
   print(name,S,e,len(ids),{k:int(sum(p[ids]==k)) for k in range(1,7)},'ratio',None if w is None else w.max()/w.min(),'weights',w,flush=True)
   if name=='all' and S in [1e-9,1e-8] and e==1e-5:
    with open(here/f'expanded_S{S:.0e}.csv','w') as f:
     wr=csv.writer(f);wr.writerow(['candidate_rank','order','phase','Bmin','Bmax',*['A'+str(i) for i in range(m)]])
     wr.writerows([i+1,p[i],d[i],B[i].min(),B[i].max(),*A[i]] for i in ids)
# widest diagnostic phase band of the two, within all finite-order candidates.
ids=ix(1e-9,1e-5,masks['all']);w=opt(ids)
print('main certificate',w,'ranks',ids+1,'check',A[ids]@w if w is not None else None)
# verify grid12 robustness using identical integer indices
z12=np.load(base/'angles12.npz')
d12=r@z12['phase'];B12=r@z12['alpha']*float(z12['T'])
lo=d12+1e-9*np.minimum(0,B12.min(axis=1));hi=d12+1e-9*np.maximum(0,B12.max(axis=1))
ids12=np.flatnonzero(np.ceil((lo-1e-5)/(2*np.pi))<=np.floor((hi+1e-5)/(2*np.pi)))
print('grid12 same set',np.array_equal(ids,ids12),'check',A[ids12]@w if w is not None else None)
