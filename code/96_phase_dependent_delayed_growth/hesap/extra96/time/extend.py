"""Additional integrations for H96. Usage: python3 extend.py EXTRACTED_IX label."""
import os,sys,csv,time
for key in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'): os.environ[key]='1'
from pathlib import Path
ix=Path(sys.argv[1]).resolve()
sys.path.insert(0,str(ix/'h96e_motion'))
from calc import Ground,initial,den
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
import numpy as np
q=ix/'h96f_32'
name=sys.argv[2]
b=Ground(s=.5,k=32,N=150,n=384); T=b.T
dur=1056; start=0
if name in ('plus','minus','plustight','minustight','plus423','minus423','plus423tight','minus423tight'):
    target=float(np.load(q/'audit/k32.npz')['N0'])
    def yzero(x):
        y,_=initial(b,x,0,slowphase=.5)
        y[:33]=x*b.U[:,b.pos]
        return y
    eps=brentq(lambda x:den(b,yzero(x)[None,:])[2][0]-target,.0038,.0044,xtol=1e-15)
    if "423" in name:eps=.00423
    y0=yzero(eps)
    sl=.5
    if name.startswith('minus'):y0[33:]*=-1;sl=-.5
    N0=den(b,y0[None,:])[2][0]
    assert ("423" in name or abs(N0-target)<2e-13) and abs(b.constraint(y0))<1e-14
else:
    source=np.load(q/'audit'/(name+'.npz'))
    with (q/('test32.csv' if name.startswith('z') else 'summary.csv')).open() as f:
        row,=[r for r in csv.DictReader(f) if r['name']==name]
    y0=source['Y24'][-1].copy()
    start=int(round(source['t'][-1])); assert start%24==0
    assert np.allclose(source['w'],b.w,rtol=1e-7,atol=1e-9) and abs(b.constraint(y0))<1e-13
    eps=float(row['xi']);N0=float(row['N0']);sl=float(row.get('sl',row.get('phase')))
    assert abs(den(b,y0[None,:])[2][0]/N0-source['S'][-1])<1e-7
    dur=2112-start
def stop(t,y):return np.linalg.norm(y[:33])-.30
stop.terminal=True
stop.direction=1
def event(t,y):return np.linalg.norm(y[:33])-.25
def double(t,y):return np.linalg.norm(np.r_[b.inv@y[:33]*b.w,b.inv@y[33:]])-2*N0
double.direction=1
last=-1
then=time.monotonic()
def fun(t,y):
    global last
    a=int(t/T/100)
    if a!=last:print('progress',a*100,round(time.monotonic()-then,2),flush=True);last=a
    return b.rhs(t,y)
print('start', name,eps,sl,N0,start,dur,b.constraint(y0),flush=True)
tol=2e-9 if not name.endswith('tight') else 5e-10
sol=solve_ivp(fun,(0,T*dur),y0,rtol=tol,atol=tol*eps*1e-3,t_eval=np.arange(16*dur+1)/16*T,events=[stop,event,double],method='DOP853')
assert sol.success
Y=sol.y.T;tt=sol.t/T+start
if sol.status==1:Y=np.vstack([Y,sol.y_events[0][0]]);tt=np.r_[tt,sol.t_events[0][0]/T+start]
R,_,S,F,_=den(b,Y);S=S/N0
cf=np.array([b.constraint(y) for y in Y])
np.savez_compressed(name+'.npz',t=tt,S=S,R=R,CF=cf,Y24=Y[::384],end=Y[-1],N0=N0,eps=eps,phase=sl,stops=sol.t_events[0]/T+start,radial=sol.t_events[1]/T+start,up2=sol.t_events[2]/T+start,tol=tol,U=b.U,w=b.w)
out=dict(name=name,eps=eps,sl=sl,N0=N0,start=start,end=tt[-1],peak=S.max(),tpeak=tt[S.argmax()],Rmax=R.max(),Slast=S[-1],CF=max(abs(cf)),stop=sol.status,nfev=sol.nfev,first2=tt[np.flatnonzero(S>2)[0]] if np.any(S>2) else '',tol=tol)
with open(name+'.csv','w') as f:
    w=csv.DictWriter(f,fieldnames=list(out));w.writeheader();w.writerow(out)
print(out)
