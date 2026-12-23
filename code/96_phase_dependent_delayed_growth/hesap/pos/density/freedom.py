"""Compare individual source forces and total force on each spatial grid.
Run after density.py, supplying the IX path. No time evolution.
"""
from pathlib import Path
import sys,os,csv
for k in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):os.environ[k]='1'
import numpy as np
from scipy.special import roots_legendre
from scipy.optimize import linprog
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
 V=np.polynomial.legendre.legvander(z,n)
 ints=np.empty((n,n));ints[:,0]=z+1
 ints[:,1:]=(V[:,2:]-V[:,:-2])/(2*np.arange(1,n)+1)
 I=ints@((np.arange(n)+.5)[:,None]*V[:,:n].T*wz[None,:])
 B=m.H[0];op=B.T*w[None,:]
 for j,y in enumerate(arc):
  rec=info[(tag,24*j)]
  r,L=[float(rec[k]) for k in ('r','L')]
  q=b.q+y[1:33]; N=m.W*np.exp(B@q); A=N**2
  nz=-(m.A+m.H[1]@q)*m.L/np.sqrt(1-z**2)
  target=r*b.g+L*b.l; scale=np.linalg.norm(target); basis=2*op@(1/A)
  b0=basis/np.linalg.norm(basis)
  mat=op-2*((op/A)@I)*(A*nz)
  orth=np.eye(32)-np.outer(b0,b0)
  separate=r*b.g/3+L*b.l/4
  obstruction=np.linalg.norm(orth@(mat@Y[j]-separate))/np.linalg.norm(separate)
  # Fit the total force using a single positive polynomial for the wall.
  # xi polynomial degree, constants eliminated by the mean. Scale in 1e-3.
  degree_pol=96
  M=V[:,1:1+degree_pol]; M=M-w@M
  A0=orth@mat@M
  rhs=orth@(mat@(4*Y[j]-r)-target)
  U,S,Vt=np.linalg.svd(A0,full_matrices=False)
  rank=int(sum(S>S[0]*1e-8))
  a=1.e-3
  eq=Vt[:rank];be=(U[:,:rank].T@rhs)/(S[:rank]*a)
  co=eq.T@be
  need=(np.maximum(Y[j],0)-r)/a
  margin=min(M@co-need)
  lp=0
  if margin<.05:
   lp=1
   # max margin at the quadrature nodes subject to a bound on wall
   sol=linprog(np.r_[np.zeros(degree_pol),-1.],
     A_ub=np.block([[-M,np.ones((n,1))],[M,np.zeros((n,1))]]),
     b_ub=np.r_[-need,(.1-r)*np.ones(n)/a],
     A_eq=np.c_[eq,np.zeros(rank)],b_eq=be,bounds=(-50.,50.),method='highs',
     options={'primal_feasibility_tolerance':1e-7,'dual_feasibility_tolerance':1e-7})
   assert sol.success, (j,sol.message)
   co=sol.x[:-1]; margin=min(M@co-need)
  wall=r+a*M@co
  # Reconstruct the two pressures, match each mean power when possible.
  pt=B@(y[34:]*float(rec['factor']))
  D=w@(pt/A)
  P0=[];cs=[];powers=[];forces=[]
  for src,c,targ in [(wall,3,r*b.g),(Y[j]-wall,4,L*b.l)]:
   const=((targ-c*mat@src)@(y[34:]*float(rec['factor'])))/(2*D) if j else 0.
   cs.append(const)
   P0.append(-c*(I@(A*src*nz))/A)
  if j==0:cs[0]=basis@(target-mat@(4*Y[j]-wall))/(basis@basis)
  for k,(src,c,targ) in enumerate([(wall,3,r*b.g),(Y[j]-wall,4,L*b.l)]):
   P=P0[k]+cs[k]/A
   powers.append(abs(w@((c*src+2*P)*pt)-targ@(y[34:]*float(rec['factor']))))
   forces.append(op@(c*src+2*P))
  diff=np.linalg.norm(sum(forces)-target)/scale
  if j in [0,27,49] or margin<0:print(tag,j*24,obstruction,rank,diff,margin,lp,flush=True)
  row=dict(run=tag,tau=24*j,ratio=obstruction,rank=rank,margin=a*margin,lp=lp,
           rel=diff,errpow=max(powers),weight_err=max(abs(w@wall-r),abs(w@(Y[j]-wall)-L)),
           wallmin=min(wall),Lmax=max(Y[j]-wall),rC=cs[0],LC=cs[1],Smin=S[rank-1],Snext=S[rank])
  row.update({'c'+str(k):e for k,e in enumerate(np.r_[r-w@V[:,1:1+degree_pol]@(a*co),a*co])})
  if tag=='k32fine':
   coarse=rows[j]
   assert coarse['tau']==j*24
   wall2=V[:,:1+degree_pol]@np.array([coarse['c'+str(k)] for k in range(degree_pol+1)])
   pressure_C=coarse['rC']+coarse['LC']
   diff2=np.linalg.norm(mat@(4*Y[j]-wall2)+basis*pressure_C-target)/scale
   row.update(transfer=diff2,transfer_mean=abs(w@wall2-r),transfer_margin=min(wall2-np.maximum(Y[j],0)))
  else:row.update(transfer='',transfer_mean='',transfer_margin='')
  rows.append(row)
 sub=[x for x in rows if x['run']==tag]
 for k in ['ratio','margin','rank','lp','rel','errpow','weight_err','Smin','Snext']:
  print(k,min(r[k] for r in sub),max(r[k] for r in sub),sum(r[k]>0 for r in sub),flush=True)
for k in ['transfer','transfer_mean','transfer_margin']:
 print(k,min(r[k] for r in sub),max(r[k] for r in sub))
with (here/'freedom.csv').open('w') as f:
 wr=csv.DictWriter(f,fieldnames=list(rows[0]));wr.writeheader();wr.writerows(rows)
