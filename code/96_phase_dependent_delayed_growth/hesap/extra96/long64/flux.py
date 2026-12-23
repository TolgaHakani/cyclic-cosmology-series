"""Momentum check on actual 64-mode states. Run after full64.py on all four tags. No reintegration."""
from pathlib import Path
import os,sys,csv
for s in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):os.environ[s]='1'
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'momentum'))
from momentum import evaluate,np
from balance import Flow
f=Flow(k=64,N=150,n=384)
m=f.m
rows=[]
for tag in ['k32','k32matched','z0_03920','z1_04220']:
 r=np.load(here/('full64_'+tag+'.npz'))
 y=r['Y24']
 t=r['t'][::384]
 assert len(t)==len(y) and (t[-1]==(1200 if tag.startswith('k') else 1056) or '--partial' in sys.argv)
 a,b,g,err=evaluate(m,y[:,1:65],y[:,66:],y[:,65])
 w=lambda v:np.sqrt(m.w@(v*v))
 u,s,h=w(a),w(b),w(g)
 for j,p in enumerate(t):
    rows.append(dict(tag=tag,tau=p,NCM=u[j],sigma=s[j],flux=h[j],ratio=u[j]/s[j] if s[j]>1.e-14 else '',err=err[j],CF=r['C'][int(p)]))
 p=u.argmax()
 print(tag,'global',np.linalg.norm(u)/np.linalg.norm(s),'peak',t[p],u[p],u[p]/s[p],h[p])
 if t[-1]>=1176:print(tag,'1176',u[49],s[49],u[49]/s[49],h[49])
if '--partial' not in sys.argv:
 with (here/'flux.csv').open('w') as fp:
    w=csv.DictWriter(fp,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
