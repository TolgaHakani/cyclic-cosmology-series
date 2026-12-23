"""Preserve xi, z and all quadratic actions, flip fast displacement, solve for the slow phase.
Run in this folder with extracted IX directory followed by z0_03920 or k32.
"""
from pathlib import Path
import os,sys,csv
for k in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):os.environ[k]='1'
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
ix=Path(sys.argv[1]).resolve()
sys.path.insert(0,str(ix/'h96e_motion'))
from calc import Ground,initial,den
tag=sys.argv[2]
eps={'z0_03920':.00392,'k32':.004}[tag]
tol=5.e-10 if len(sys.argv)>3 and sys.argv[3]=='tight' else 2.e-9
label=tag+('_tight' if tol<1.e-9 else '')
ref=np.load(ix/'h96f_32/audit'/(tag+'.npz'))
b=Ground(s=.5,k=32,N=150,n=384)
base,z=initial(b,eps,0.,slowphase=0.)
assert np.max(abs(base-ref['Y24'][0]))<1.e-10
assert b.pos==3
def state(phi):
    p=np.zeros(33);v=p.copy()
    p[3]=-eps
    p[0]=z*eps*b.R*np.cos(phi)
    v[0]=-z*eps*b.R*b.w[0]*np.sin(phi)
    return np.r_[b.U@p,b.U@v]
def actions(y):
    m=b.inv@y[:33];u=b.inv@y[33:]
    return ((m*b.w)**2+u**2)/(2*b.w)
angle=brentq(lambda phi:b.constraint(state(phi)),0.,np.pi,xtol=1.e-13)
y=state(angle)
actdiff=np.max(abs(actions(y)-actions(ref['Y24'][0])))
N0=float(den(b,y[None,:])[2][0])
assert actdiff<1e-15 and abs(N0-ref['N0'])<1.e-13 and abs(b.constraint(y))<1.e-14
print('started',tag,eps,z,angle/np.pi,actdiff,N0,b.constraint(y),flush=True)
L=1056
def stop(t,y):return np.linalg.norm(y[:33])-.30
stop.terminal=True;stop.direction=1
def event(t,y):return np.linalg.norm(y[:33])-.25
def cross(t,y):return np.linalg.norm(np.r_[b.inv@y[:33]*b.w,b.inv@y[33:]])-2*N0
cross.direction=1
sol=solve_ivp(b.rhs,(0,b.T*L),y,method='DOP853',rtol=tol,atol=tol*eps*.001,t_eval=b.T*np.arange(16*L+1)/16,events=[stop,event,cross])
assert sol.success
Y=sol.y.T;t=sol.t/b.T
if sol.status==1:Y=np.vstack([Y,sol.y_events[0][0]]);t=np.r_[t,sol.t_events[0][0]/b.T]
R,_,S,_,_=den(b,Y);S/=N0
C=np.array([b.constraint(row) for row in Y])
np.savez_compressed(label+'.npz',t=t,S=S,R=R,Y24=Y[::384],end=Y[-1],CF=C,N0=N0,eps=eps,z=z,phi=angle,phi3=np.pi,tol=tol,e0=sol.t_events[0]/b.T,e1=sol.t_events[1]/b.T,e2=sol.t_events[2]/b.T)
rec=dict(ref=tag,eps=eps,z=z,phi_pi=angle/np.pi,actdiff=actdiff,N0=N0,end=t[-1],tol=tol,stop=sol.status,oldmax=ref['S'][:16*L+1].max(),peak=S.max(),tpeak=t[S.argmax()],Rmax=R.max(),cfmax=max(abs(C)),first=t[np.flatnonzero(S>2)[0]] if np.any(S>2) else '')
with open(label+'.csv','w') as f:
 w=csv.DictWriter(f,fieldnames=list(rec));w.writeheader();w.writerow(rec)
print(rec)
