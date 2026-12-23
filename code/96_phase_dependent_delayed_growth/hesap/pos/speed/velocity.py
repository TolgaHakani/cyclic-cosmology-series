"""Conditional uniqueness by velocity deviation on the 14 localized windows.
Run python velocity.py /path/to/H96_Dokuzuncu_Hesap [crossing_windows.csv] [output_directory].
Requires IX force.so. Window locations supplied by ../pos/refine88.py.
Assumptions of that enclosure remain necessary. Uniform velocity deviations
are additional hypotheses, not a consequence of the sample comparisons.
All velocity vectors and time intervals in the test use tau=t/T_plus.
"""
import os, sys, csv
from pathlib import Path
sys.dont_write_bytecode=True
for key in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[key]='1'
import numpy as np
ix=Path(sys.argv[1]).resolve()
here=Path(__file__).resolve().parent
win=Path(sys.argv[2]) if len(sys.argv)>2 else here.parent/'pos/crossing_windows.csv'
dest=Path(sys.argv[3]) if len(sys.argv)>3 else here
sys.path.insert(0,str(ix/'h96e_motion'))
from calc import Ground
from scipy.integrate import solve_ivp
m=Ground(s=.5,k=32,N=150,n=384)
with np.load(ix/'h96f_32/results/k32.npz',allow_pickle=False) as f:
    Y=f['Y']
with win.open() as f:
    windows=list(csv.DictReader(f))
if len(windows)!=14: raise ValueError('Expected 14 windows')
e=1e-6
r=.25
rows=[]
for record in windows:
    j=int(record['j'])
    sign={'exit':1,'entry':-1}[record['kind']]
    a,b=[float(record[k]) for k in ('tau_left','tau_right')]
    width=b-a
    if not (j/16<=a<b<=(j+1)/16): raise ValueError('Wrong interval')
    if sign*(r-np.linalg.norm(Y[j,:33]))<=e or sign*(np.linalg.norm(Y[j+1,:33])-r)<=e:
        raise ValueError('Endpoint sign not separated')
    sol=solve_ivp(m.rhs,(0,m.T/16),Y[j],method='DOP853',rtol=2e-12,atol=.004*2e-12*.001,
                  max_step=m.T/128,dense_output=True)
    if not sol.success: raise ArithmeticError(sol.message)
    t=np.linspace(a-j/16,b-j/16,257)
    y=sol.sol(t*m.T).T
    x=y[:,:33]
    V=m.T*y[:,33:]
    V0=V[0]
    v=np.linalg.norm(V0)
    p=sign*(x[0]@V0)
    limit=(p-v*(e+width*v))/(r+width*v)
    dev=np.max(np.linalg.norm(V-V0,axis=1))
    min_dot=np.min(sign*np.sum(x*V,axis=1))
    rows.append(dict(j=j,kind=record['kind'],tau_a=a,tau_b=b,width=width,velocity_norm_a=v,
                     oriented_dot_a=p,strict_deviation_limit=limit,n_samples=257,
                     max_sampled_deviation=dev,min_sampled_oriented_dot=min_dot,
                     conditional_margin_at_0008=p-v*(e+width*v)-.008*(r+width*v)))
dest.mkdir(exist_ok=True,parents=True)
with (dest/'velocity_windows.csv').open('w',newline='') as f:
    wr=csv.DictWriter(f,fieldnames=rows[0],lineterminator='\n')
    wr.writeheader();wr.writerows(rows)
for k in ('velocity_norm_a','oriented_dot_a','strict_deviation_limit','max_sampled_deviation',
          'min_sampled_oriented_dot','conditional_margin_at_0008'):
    print(k,min(p[k] for p in rows),max(p[k] for p in rows))
