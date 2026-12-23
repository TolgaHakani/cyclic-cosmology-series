"""A no-refit test of the time component of conservation. The spatial test is separate."""
from pathlib import Path
import sys,csv,numpy as np
here=Path(__file__).resolve().parent
root=here.parent
sys.path.insert(0,str(root/'local'))
from evolve import World
def save(name,rows):
 with (here/name).open('w') as f:
  w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
def crossing(t,s,q):
 k=np.flatnonzero(s>q)
 return t[k[0]] if len(k) else ''
# Matched output times and identical physical low-mode initial state.
cases=[]
for a in ('k32','k32matched','z0_03920','z1_04220'):
 x=np.load(Path(sys.argv[1])/'h96f_32/audit'/(a+'.npz'))
 y=np.load(root/'extra96/long64'/('full64_'+a+'.npz'))
 assert len(x['t'])==len(y['t']) and np.max(abs(x['t']-y['t']))<1e-8
 assert y['delta']==0 and abs(y['initial_cf'])<1e-14
 assert not np.any(y['Y24'][0,33:65]) and not np.any(y['Y24'][0,98:])
 for q in [2,4,6]:
  s=x['S'];p=y['S'];t=y['t']
  v=crossing(t,s,q);w=crossing(t,p,q)
  cases.append(dict(tag=a,q=q,first32=v,first64=w,same=int(v==w),flag_changes=np.count_nonzero((s>q)!=(p>q)),max32=max(s),max64=max(p),max_diff=np.max(abs(s-p))))
for k in cases: print(k['tag'],k['q'],k['first32'],k['first64'],k['flag_changes'])
save('first_passages.csv',cases)
series=[]
for n in (384,512,768):
 b=World(n)
 norm=lambda z:np.sqrt(b.w@(z*z))
 for t,tag in [(0,None),(120,'x'),(340,'more_x')]:
  y=b.v0 if t==0 else np.load(root/'local/out'/(tag+str(n)+'.npz'))['last']
  p=y[:n];Y=y[6*n:7*n];p0=b.v0[:n];Y0=b.v0[6*n:7*n]
  al=b.A+b.deriv(p)/b.J
  h=b.rhs(t,y,detail=True)
  for j in [0,1]:
   for m in [0,2]:
    r=b.r0*np.exp(j*(p-p0)-y[-5]);L=(Y0-b.r0)*np.exp(m*(p-p0))
    # βY' + (c+2β)αY. Evaluate each component separately.
    mr=(j-3)/2*b.deriv(r)/b.J+j*al*r
    ml=(m-4)/2*b.deriv(L)/b.J+m*al*L
    series.append(dict(n=n,t=t,j=j,m=m,normY=norm(Y),rel=norm(r+L-Y)/norm(Y),relmean=abs(b.w@(r+L-Y))/norm(Y),rad_r=norm(mr),rad_L=norm(ml),constraint=h['Hconstraint'],momentum=h['Mconstraint']))
  print(n,t,*[round(e['rel'],10) for e in series[-4:]],'rad L',min(e['rad_L'] for e in series[-4:]))
save('transport.csv',series)
assert max(d['rel'] for d in series if d['t']==0)<1e-12
assert min(d['rad_L'] for d in series if d['t']==0)>1e-7
for t in [120,340]:
 sub=[e for e in series if e['t']==t]
 for r,s in zip(sub[4:8],sub[8:]):
  assert abs(s['rel']-r['rel'])<1e-6
 assert min(e['rel'] for e in sub)>1e-5

