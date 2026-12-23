"""Compatibility of two separately conserved effective components at fixed pressures.
Run after density.py and momentum/scale.py. No fitting to obtain equations of state.
"""
from pathlib import Path
import os,sys,csv
for k in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):os.environ[k]='1'
import numpy as np
import sympy as sp
ix=Path(sys.argv[1]).resolve()
here=Path(__file__).resolve().parent
sys.path.insert(0,str(ix/'h96d_balance'))
from balance import Ground
b,x=sp.symbols('beta w')
fac=1+4*b-3*x-b*(1+3*x-2*b)
assert sp.expand(fac-(b+1)*(2*b+1-3*x))==0
for v,powr in [(sp.Rational(-2,3),[0,1]),(-1,[0,2])]:
 roots=sp.solve(fac.subs(x,v),b)
 print(v,roots)
 assert sorted(sp.simplify(2-(1+4*r-3*v)/r) for r in roots)==powr
rows=[]
def loadfile(path):
 with path.open() as f:return {(a['run'],int(a['tau'])):a for a in csv.DictReader(f)}
orig=loadfile(here/'density.csv');scale=loadfile(here.parent/'momentum/scale.csv')
for tag,degree,n in [('k32',150,384),('k32fine',196,512)]:
 model=Ground(s=.5,k=32,N=degree,n=n);m=model.f.m
 data=np.load(here/('profiles_'+tag+'.npz'));w=m.w
 assert max(abs(w-data['w']))<1.e-13
 Y=np.load(ix/'h96f_32/audit'/(tag+'.npz'))['Y24']
 for i,y in enumerate(Y[1:],1):
  tau=24*i;key=(tag,tau)
  p=m.H[0]@(model.q+y[1:33]);N=m.W*np.exp(p)
  a=float(scale[key]['scale'])
  pt=m.H[0]@(a*y[34:])
  assert abs(a-float(orig[key]['factor']))<1e-12
  r=float(orig[key]['r']);L=float(orig[key]['L']);E=data['Y'][i]
  def norm(X):return np.sqrt(w@X**2)
  assert abs(w@E-r-L)<1.e-12
  # Center and scale the second column to avoid numerical ill-conditioning.
  X=(N-w@N)/norm(N-w@N)
  B=np.stack([np.ones(n),X,X**2],axis=1)
  root=np.sqrt(w)
  U,R=np.linalg.qr(root[:,None]*B,mode='reduced')
  y0=root*E
  ratio=np.linalg.norm(y0-U@(U.T@y0))/norm(E)
  c,_,rank,_=np.linalg.lstsq(root[:,None]*np.c_[N**0,N,N*N],y0,rcond=None)
  assert rank==3 and abs(ratio-norm(E-c[0]-c[1]*N-c[2]*N**2)/norm(E))<1.e-10
  rec=dict(run=tag,tau=tau,span_error=ratio,range_pdot=np.ptp(pt),range_N=np.ptp(N),min_N=min(N),cond=np.linalg.cond(R))
  errors=[]
  for j in [0,1]:
   for k in [0,2]:
    target=r*N**j/(w@N**j)+L*N**k/(w@N**k)
    val=norm(E-target)/norm(E)
    assert ratio<=val+1.e-12
    errors.append(val);rec['err_'+str(j)+str(k)]=val
  rec['best_four']=min(errors);rows.append(rec)
 forkey=[x for x in rows if x['run']==tag]
 print(tag,'minima',[(k,min(a[k] for a in forkey)) for k in ('span_error','range_pdot','range_N','best_four')])
 print(forkey[26]);print(forkey[48])
with (here/'conservation.csv').open('w') as f:
 w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
