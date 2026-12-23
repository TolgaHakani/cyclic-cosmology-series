"""Validate all four runs against IX. Use PYTHON report.py IX, from this directory."""
import os,sys,csv,numpy as np
from pathlib import Path
d=Path(sys.argv[1]).resolve()/'h96f_32/audit'
here=Path(__file__).parent
allrows=[]
for tag in ['k32','k32matched','z0_03920','z1_04220']:
 r=np.load(d/(tag+'.npz')); z=np.load(here/('full64_'+tag+'.npz'))
 t=z['t'];s=z['S'];n=len(t);Y=z['Y24'];A=r['Y24'][:len(Y)];m=len(A)
 assert len(t)==16*int(t[-1])+1 and np.max(abs(t-r['t'][:n]))<1e-8
 assert t[-1]==(1200 if tag.startswith('k') else 1056) or '--partial' in sys.argv
 assert float(z['delta'])==0. and np.max(abs(Y[0,33:65]))==0 and np.max(abs(Y[0,98:]))==0
 assert float(z['N0'])==float(r['N0']) and abs(float(z['initial_cf']))<1.e-14
 # Pull coordinates back to the common, archived origin using the common initial state
 inv=np.linalg.inv(r['U'])
 def norm(x):
  return np.linalg.norm(np.c_[x[:,:33]@inv.T*r['w'],x[:,33:]@inv.T],axis=1)/float(r['N0'])
 X=np.c_[Y[:,:33]-Y[0,:33]+A[0,:33],Y[:,65:98]]
 assert max(abs(norm(X)-s[::384]))<1.e-10 and max(abs(norm(A)-r['S'][::384][:m]))<1.e-10
 e=s-r['S'][:n]
 def first(x):
  hits=np.flatnonzero(x>2)
  return t[hits[0]] if hits.size else ''
 row=dict(tag=tag,L=t[-1],xi=float(z['eps']),N0=float(r['N0']),max32=r['S'][:n].max(),max64=s.max(),t64=t[s.argmax()],t2_32=first(r['S'][:n]),t2_64=first(s),dSmax=max(abs(e)),dt_dSmax=t[abs(e).argmax()],dN24max=max(norm(X-A)),Qhi=max(z['Qhigh']),Vhi=max(z['Vhigh']),CFinit=float(z['initial_cf']),CFmax=max(abs(z['C'])),CFscaled=max(abs(z['C']))/(3*.0004021285221107065),R24max=np.linalg.norm(X[:,:33],axis=1).max())
 assert row['dN24max']>=max(abs(e[::384]))-1.e-12
 print(tag,*[f'{k}={float(row[k]):.7g}' for k in ('L','max64','t64','dSmax','dN24max','Qhi','Vhi','CFscaled')],row['t2_64'])
 allrows.append(row)
if '--partial' not in sys.argv:
 with (here/'convergence.csv').open('w') as f:
  w=csv.DictWriter(f,fieldnames=list(row));w.writeheader();w.writerows(allrows)
