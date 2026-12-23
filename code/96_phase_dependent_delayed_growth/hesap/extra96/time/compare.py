"""Action matching and finite horizon classifications. Run after all continuations."""
import numpy as np, csv, sys, os
from pathlib import Path
root=Path(__file__).resolve().parent
ix=Path(sys.argv[1]).resolve()
m=ix/'h96f_32/audit'
def metrics(t,s):
 return {f'M{p}':max(s[t<=p+1.e-10]) for p in [570,1056]}
def load(a):return np.load(root/(a+'.npz'))
out=[]
for lab in ('plus','minus','plus423','minus423'):
 a=load(lab)
 b=load(lab+'tight')
 assert np.max(abs(a['Y24'][0]-b['Y24'][0]))==0
 s=a['S'];t=a['t'];v=b['S']
 assert len(v)==len(s)==16897 and a['stops'].size==b['stops'].size==0
 for q,l in [(2,570),(2,1056),(8,1056)]:
  mask=t<l+1.e-10
  assert (max(s[mask])>q)==(max(v[mask])>q)
 hits=np.flatnonzero(s>2); tight=np.flatnonzero(v>2)
 assert len(hits)==len(tight)==0 or hits[0]==tight[0]
 out.append(dict(run=lab,**metrics(t,s),first2=t[hits[0]] if len(hits) else '',maxdS=max(abs(s-v)),dM=abs(max(s)-max(v))))
print(out)
with (root/'tolerance.csv').open('w') as f:
 w=csv.DictWriter(f,fieldnames=list(out[0]));w.writeheader();w.writerows(out)
