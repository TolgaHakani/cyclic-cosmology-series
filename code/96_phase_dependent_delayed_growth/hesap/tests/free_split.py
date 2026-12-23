"""Relaxed, weighted projection diagnostics on three snapshots of model A.
No density signs or mean constraints are imposed in the fits.
The shared fit uses the same two constants at all times."""
from pathlib import Path
import sys,csv
import numpy as np
here=Path(__file__).resolve().parent
root=here.parent
sys.path.insert(0,str(root/'local'))
from evolve import World
rows=[]
for n in (384,512,768):
 world=World(n)
 def fit(t,j,m,x,u,spread):
    coeff,_,rank,sv = np.linalg.lstsq(x,u,rcond=1e-12)
    err=x@coeff-u
    val=np.linalg.norm(err)/np.linalg.norm(u)
    k=dict(n=n,t=t,j=j,m=m,rank=rank,ratio=val,
           orth=np.max(abs(x.T@err)),spread_pdot=spread)
    rows.append(k)
    return val
 joint={(j,m):[] for j in (0,1) for m in (0,2)}
 for t,tag in [(0,None),(120,'x'),(340,'more_x')]:
    y=world.v0 if t==0 else np.load(root/'local/out'/(tag+str(n)+'.npz'))['last']
    N=world.W*np.exp(y[:n]);b=y[-5];Y=y[6*n:7*n]
    sw=np.sqrt(world.w); target=sw*Y
    sn=np.linalg.norm(target)
    spread=np.ptp(y[3*n:4*n])
    if t==120: assert spread>1.35e-4
    rel=fit(t,-1,-1,sw[:,None]*np.stack([N**k for k in (0,1,2)],axis=1),target,spread)
    for j,m in joint:
       X=sw[:,None]*np.stack([np.exp(-b)*N**j,N**m],axis=1)
       v=fit(t,j,m,X,target,spread)
       assert v+1.e-13>=rel
       joint[j,m].append((X/sn,target/sn))
    print(n,t,'relaxed span',rel,'best branch',min(r['ratio'] for r in rows[-4:]),'spread',spread)
 for j,m in joint:
    x,u=map(np.concatenate,zip(*joint[j,m]))
    fit('joint',j,m,x,u,'')
 print('joint',[(r['j'],r['m'],r['ratio']) for r in rows[-4:]])
 assert max(r['orth'] for r in rows[-4:])<1.e-7
with (here/'free_split.csv').open('w') as f:
 w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)

