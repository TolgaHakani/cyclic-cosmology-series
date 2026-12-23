"""Check phase root brackets, the same-action intervention and its tighter rerun."""
from pathlib import Path
import csv,sys,os
for k in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):os.environ[k]='1'
import numpy as np
ix=Path(sys.argv[1]).resolve()
here=Path(__file__).resolve().parent
sys.path.insert(0,str(ix/'h96e_motion'))
from calc import Ground,initial
b=Ground(s=.5,k=32,N=150,n=384)
rows=[]
for tag in ('z0_03920','k32'):
 r=np.load(ix/'h96f_32'/'audit'/(tag+'.npz'))
 z=np.load(here/(tag+'.npz'))
 def y(phase):
  p=np.zeros(33);v=p.copy();p[b.pos]=-float(z['eps'])
  amp=float(z['eps'])*float(z['z'])*b.R
  p[0]=amp*np.cos(phase);v[0]=-amp*b.w[0]*np.sin(phase)
  return np.r_[b.U@p,b.U@v]
 def acts(z):
  return ((b.w*(b.inv@z[:33]))**2+(b.inv@z[33:])**2)/(2*b.w)
 assert np.max(abs(z['Y24'][0]-y(float(z['phi']))))<1.e-12
 l,h=[float(b.constraint(y(a*np.pi))) for a in (.15,.17)]
 assert l*h<0
 row=dict(tag=tag,N0=float(z['N0']),phi=float(z['phi'])/np.pi,C15=l,C17=h,Croot=float(b.constraint(y(float(z['phi'])))),maxdI=max(abs(acts(r['Y24'][0])-acts(z['Y24'][0]))),M0=max(r['S'][:16897]),M1=max(z['S']),dStight='')
 if tag=='z0_03920':
  if (here/(tag+'_tight.npz')).exists():
   twin=np.load(here/(tag+'_tight.npz'))
   assert max(twin['S'])<2.
   row['dStight']=max(abs(z['S']-twin['S']))
  else:assert '--partial' in sys.argv
 print(row);rows.append(row)
if '--partial' not in sys.argv:
 with (here/'compare.csv').open('w') as f:
  w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
