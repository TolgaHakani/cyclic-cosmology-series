"""Combined statistics on the IX archive and its continuations. Run with path to IX."""
from pathlib import Path
import numpy as np,sys,csv
d=Path(__file__).resolve().parent
q=Path(sys.argv[1]).resolve()/'h96f_32/audit'
rows=[]
for name in ['k32','k32matched','z0_03910','z1_04220','plus','minus','plus423','minus423','plustight','minustight']:
 z=np.load(d/(name+'.npz'));n=z['t'][0]
 assert z['stops'].size==0
 if n>0:
  r=np.load(q/(name+'.npz'))
  assert np.array_equal(r['Y24'][-1],z['Y24'][0]) and abs(r['t'][-1]-n)<1e-9
  assert abs(r['S'][-1]-z['S'][0])<1e-10 and abs(z['N0']/r['N0']-1)<1e-12
  S=np.r_[r['S'][:-1],z['S']]; t=np.r_[r['t'][:-1],z['t']]
 else:
  S=z['S'];t=z['t']
 assert np.max(abs(t-np.arange(len(t))/16))<1e-9 and abs(t[-1]-(2112 if n else 1056))<1.e-9
 hits=np.flatnonzero(S>2)
 out=dict(name=name,xi=float(z['eps']),phi_pi=float(z['phase']),N0=float(z['N0']),end=t[-1],M=S.max(),tpeak=t[S.argmax()],first=t[hits[0]] if len(hits) else '',count=len(hits),max_dS_opposite='',max_dS_tight='',maxCF_new=np.max(abs(z['CF'])))
 if name.startswith('plus'):
  m=np.load(d/(name.replace('plus','minus')+'.npz'))
  assert float(z['eps'])==float(m['eps']) and float(z['N0'])==float(m['N0'])
  assert np.array_equal(z['Y24'][0,:33],m['Y24'][0,:33]) and np.array_equal(z['Y24'][0,33:],-m['Y24'][0,33:])
  out['max_dS_opposite']=max(abs(S-m['S']))
 if name in ('plus','minus'):
  out['max_dS_tight']=max(abs(S-np.load(d/(name+'tight.npz'))['S']))
 rows.append(out)
 print(name,*[out[k] for k in ('M','tpeak','first','max_dS_opposite','max_dS_tight')])
with (d/'combined.csv').open('w') as f:
 w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
