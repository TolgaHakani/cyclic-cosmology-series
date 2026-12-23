"""Full two phase test (run once per tag k32, k32matched). 64 profiles, common 32 coordinates.
Usage python3 -B full64.py PATH_TO_IX k32 1200. Outputs written to current directory.
Compile the standard IX force.so first. Uses the unchanged force implementation.
"""
from pathlib import Path
import sys,time,csv,os,subprocess,tempfile,shutil
for k in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):os.environ[k]='1'
ix=Path(sys.argv[1]).resolve()
tag=sys.argv[2]
assert tag in ('k32','k32matched','z0_03920','z1_04220')
dur=int(sys.argv[3]) if len(sys.argv)>3 else 1200
assert dur%24==0 and dur<=(1056 if tag.startswith('z') else 1200)
sys.path.insert(0,str(ix/'h96d_balance'))
from balance import Ground,Flow,Closed,np,solve_ivp
from scipy.optimize import brentq
d=ix/'h96f_32'
b=Ground(s=.5,k=32,N=150,n=384)
c=Closed(Flow(k=64,N=150,n=384),2,.01)
for x,y in [(b.f.h,c.f.h[:,:,:32]),(b.g,c.g[:32]),(b.l,c.l[:32])]: assert np.max(abs(x-y))<1.e-12
ref=np.load(d/'audit'/(tag+'.npz'),allow_pickle=False)
Y0=ref['Y24'][0]
N0=float(ref['N0']);T=b.T
def props(y):
    q=y[1:65];v=y[66:]
    U,d,gam,G,ar,mn=c.f.evaluate(q,v)
    r=b.D*np.exp(c.g@q-y[0])
    L=b.La*np.exp(c.l@q)
    p=b.K*np.exp(-2*y[0])
    J=v@G@v
    return d+gam+r*c.g+L*c.l, G, r, p, J, 3*(y[65]**2+p)-U-.5*J-r-L, mn
def rhs(t,y):
    f,G,r,p,J,_,_=props(y)
    dy=np.empty_like(y)
    dy[:65]=y[65:]
    dy[65]=p-.5*J-r/6
    dy[66:]=-3*y[65]*y[66:]-np.linalg.solve(G,f)
    return dy
offset=np.r_[np.log(b.a),b.q]
def form(alpha):
    y=np.zeros(130);y[:33]=offset+Y0[:33]+alpha*b.U[:,0];y[65:98]=Y0[33:];return y
# Do not change a0: if needed correct the largest-gradient internal direction only.
initial=form(0)
initial_cf=props(initial)[5]
delta=0.
if abs(initial_cf)>1e-14:
    vec=props(initial)[0][:32];vec=vec/np.linalg.norm(vec)
    def step(x):
        y=initial.copy();y[1:33]+=x*vec;return y
    delta=brentq(lambda x:props(step(x))[5],-1e-7,1e-7,xtol=1e-16)
    initial=step(delta)
assert abs(props(initial)[5])<1e-14
def measure(Y):
    Z=np.c_[Y[:,:33]-offset,Y[:,65:98]]
    return np.linalg.norm(np.c_[Z[:,:33]@b.inv.T*b.w,Z[:,33:]@b.inv.T],axis=1)/N0
def stop(t,y):return np.linalg.norm(y[:33]-offset)-.30
stop.terminal=True;stop.direction=1
with (d/('test32.csv' if tag.startswith('z') else 'summary.csv')).open() as f:
    rec,=[r for r in csv.DictReader(f) if r['name']==tag]
eps=float(rec['xi']);rtol=2e-9
print('initial',tag,N0,initial_cf,delta,b.K,T,flush=True)
start=time.monotonic()
# fixed 24 T+ output intervals, single continuous evolution via the DOP853 integrator;
# the following chunks pass exact final states, do not reset high modes or project.
y=initial
rows=[]
path=Path('full64_'+tag)
for j in range(0,dur,24):
    times=np.arange(385)/16
    sol=solve_ivp(rhs,(0,24*T),y,rtol=rtol,atol=eps*rtol*.001,t_eval=T*times,method='DOP853',events=stop)
    assert sol.success
    Y=sol.y.T; y=Y[-1].copy()
    if sol.status==1:raise RuntimeError('R reached limit '+str(j+sol.t_events[0][0]/T))
    if j==0: rows.append(Y)
    else:rows.append(Y[1:])
    W=np.concatenate(rows); S=measure(W);tau=np.arange(len(S))/16
    C=np.array([props(w)[5] for w in W[::16]])
    tmp=path.with_suffix('.tmp.npz')
    np.savez(tmp,t=tau,S=S,Y24=W[::384],Qhigh=np.linalg.norm(W[:,33:65],axis=1),Vhigh=np.linalg.norm(W[:,98:],axis=1),C=C,delta=delta,initial_cf=initial_cf,N0=N0,T=T,K=b.K,eps=eps)
    tmp.replace(path.with_suffix('.npz'))
    first=np.flatnonzero(S>2)
    print(j+24,'seconds',round(time.monotonic()-start,1),'peak',max(S),'first',tau[first[0]] if first.size else 'none','dS',max(abs(S-ref['S'][:len(S)])),'maxCF',max(abs(C)),flush=True)
archive=dict(np.load(path.with_suffix('.npz')))
np.savez_compressed(path.with_suffix('.npz'),**archive)
