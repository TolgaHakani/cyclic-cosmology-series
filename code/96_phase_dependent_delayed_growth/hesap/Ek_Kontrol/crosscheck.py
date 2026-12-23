"""Additional check for Paper 96. Run 'python3 crosscheck.py PATH_TO_H96_Dokuzuncu_Hesap k32' and repeat with k32matched.
The unmodified IX force.cpp must be compiled as in reproduce.sh. No files in IX are modified."""
from pathlib import Path
import sys,os,csv,time
for key in ['OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS']:
    os.environ[key]='1'
import numpy as np
from scipy.integrate import solve_ivp
ix=Path(sys.argv[1]).resolve()
name=sys.argv[2]
assert name in ('k32','k32matched')
sys.path.insert(0,str(ix/'h96e_motion'))
from calc import Ground,initial,den
q=ix/'h96f_32'
with (q/'summary.csv').open() as fd:
    row,=[r for r in csv.DictReader(fd) if r['name']==name]
t0=time.monotonic()
b=Ground(s=.5,k=32,N=150,n=384)
eps=float(row['xi'])
y0,z=initial(b,eps,0,slowphase=int(float(row['phase'])))
ref=np.load(q/'audit'/(name+'.npz'),allow_pickle=False)
tt=np.arange(19201)/16
assert abs(float(row['T'])-b.T)<1e-7 and np.max(abs(y0-ref['Y24'][0]))<1e-8
print(name,b.T,eps,z,flush=True)
last=-1
def fun(t,y):
    global last
    mark=int(t/b.T/50)
    if mark>last:
        last=mark
        print(mark*50,round(time.monotonic()-t0,2),flush=True)
    return b.rhs(t,y)
rtol=2e-10
sol=solve_ivp(fun,(0,1200*b.T),y0,method='LSODA',t_eval=tt*b.T,rtol=rtol,atol=eps*rtol*.001)
assert sol.success and sol.y.shape==(66,len(tt))
y=sol.y.T
S=den(b,y)[2]; N0=S[0]; S=S/N0
d=y[::384]-ref['Y24']
err=np.sqrt(np.sum((d[:,:33]@b.inv.T*b.w)**2+(d[:,33:]@b.inv.T)**2,axis=1))/N0
cf=max(abs(b.constraint(y[j])) for j in set(range(0,len(tt),16))|{int(S.argmax())})/(3*b.kap)
def t2(s):
    j=np.flatnonzero(s>2)
    return tt[j[0]] if len(j) else ''
out=dict(run=name,phase_pi=row['phase'],xi=eps,T=b.T,N0=N0,rtol=rtol,atol=eps*rtol*.001,nfev=sol.nfev,njev=sol.njev,peak_DOP853=ref['S'].max(),peak_LSODA=S.max(),peak_difference=S.max()-ref['S'].max(),max_abs_S_difference=np.max(abs(S-ref['S'])),first_DOP853=t2(ref['S']),first_LSODA=t2(S),max_abs_CF_over_3kappa=cf,max_norm_delta_24=err.max())
print(out,flush=True)
with open('check_'+name+'.csv','w') as f:
    w=csv.DictWriter(f,fieldnames=list(out));w.writeheader();w.writerow(out)
np.savez_compressed('check_'+name+'.npz',tau=tt,S=S,Y24=y[::384],delta24=err)
