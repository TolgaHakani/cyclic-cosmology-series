"""Apply the same positional test with time-independent discrete G lower estimate.
Usage: python3 bounds/conservative.py IX_PATH. Requires the compiled IX force.
"""
import os,sys,csv
from pathlib import Path
for key in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):os.environ[key]='1'
sys.dont_write_bytecode=True
out=Path(__file__).resolve().parent;ix=Path(sys.argv[1]).resolve()
sys.path.insert(0,str(out.parent/'pos'))
import refine88 as r
sys.path.insert(0,str(ix/'h96e_motion'))
from calc import Ground,np
g=Ground(s=.5,k=32,N=150,n=384);m=g.f.m;X=m.H[8]
kap=.4/(1.+64/np.sqrt(63)*np.arcsin(np.sqrt(63)/8))
lwr=1-2*kap*(3*np.sqrt(3)*8**4/(16*np.sqrt(63)))/(.8*64)
G=np.eye(32)+(X.T*(m.w*(lwr/m.L**2-m.F)))@X
mu=np.linalg.eigvalsh(G)[0]
print('B, mu',lwr,mu,flush=True)
assert mu>.29
r.MU=.29
Y=np.load(ix/'h96f_32/results/k32.npz',allow_pickle=False)['Y']
R=np.linalg.norm(Y[:,:33],axis=1)
_,up=r.bounds(g,Y,1)
ids=np.where(up>=r.STAR)[0]
print('Candidates',len(ids),flush=True)
records=[]; windows=[]; overall_upper=max(up[up<r.STAR])
for j in ids:
 sol,ev=r.solve(g,j,Y[j],2e-12,128)
 B=sol.sol(np.linspace(0,g.T/16,257)).T
 discrepancy=np.linalg.norm(B[-1,:33]-Y[j+1,:33]);B[-1]=Y[j+1]
 kind='inside' if max(R[j:j+2])<r.STAR else 'outside' if min(R[j:j+2])>=r.STAR else 'straddling'
 status=0
 for n in r.LEVELS:
  lo,hi=r.bounds(g,B[::256//n],n)
  if not status and (min(lo)>r.STAR or max(hi)<r.STAR):status=n
  if n==256:
   overall_upper=max(overall_upper,max(hi))
   t=np.where((lo<=r.STAR)&(hi>=r.STAR))[0]
   if kind=='straddling':
    ta=(j+t[0]/n)/16;tb=(j+(t[-1]+1)/n)/16
    [p]=[row for row in ev if row['kind'] in ('entry','exit')]
    assert ta<=p['tau']<=tb
    windows.append(dict(j=j,kind=p['kind'],tau_left=ta,tau_right=tb,tau_detected=p['tau'],width=tb-ta))
   records.append(dict(j=j,category=kind,original_U=up[j],min_n=status,lower256=min(lo),upper256=max(hi),unresolved=len(t),delta_x_end=discrepancy))
r.write(out/'conservative.csv',records);r.write(out/'windows.csv',windows)
for kind in ['inside','outside','straddling']:
 sub=[row for row in records if row['category']==kind]
 print(kind,len(sub),'max split',max(x['min_n'] for x in sub),'unsolved',sum(x['min_n']==0 for x in sub),
   'min lower',min(x['lower256'] for x in sub),'max upper',max(x['upper256'] for x in sub))
print('max window',max(x['width'] for x in windows),'overall upper',overall_upper)
r.write(out/'metric.csv',[dict(B_lower=lwr,mu_numeric=mu,mu_used=r.MU,candidates=len(ids),overall_upper=overall_upper)])
