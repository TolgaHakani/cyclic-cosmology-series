"""Local restart, 32 modes, phase pi and xi=0.00423. Compile IX force.so as in IX.
Usage: python refine.py /path/to/H96_Dokuzuncu_Hesap [output_directory]
"""
import sys
import os
import csv
from pathlib import Path

sys.dont_write_bytecode = True
for key in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[key]='1'
import numpy as np
from scipy.integrate import solve_ivp
ix = Path(sys.argv[1]).resolve()
dest = Path(sys.argv[2]) if len(sys.argv)>2 else Path(__file__).resolve().parent
sys.path.insert(0, str(ix/'h96e_motion'))
from calc import Ground, den

ref = np.load(ix/'h96f_32/audit/z1_04230.npz', allow_pickle=False)
R = ref['R']
# A point on a shared boundary is assigned to both adjacent blocks.
ids = np.flatnonzero(R >= .99*R.max())
blocks = sorted(j for j in range(len(ref['Y24'])-1) if np.any((ids>=384*j)&(ids<=384*(j+1))))
print('Near-peak samples',len(ids),'blocks',blocks,flush=True)
b = Ground(s=.5,k=32,N=150,n=384)
np.testing.assert_allclose(b.w, ref['w'], rtol=1e-8)
eps = .00423
rtol = 2e-11
atol = eps*rtol*.001
def radial(t,y):
    return y[:33] @ y[33:]

def boundary(t,y):
    return np.linalg.norm(y[:33])-.25

rows = []
for j in blocks:
    lo = 24*j
    orig = slice(384*j,384*(j+1)+1)
    grid = np.arange(24*256+1)/256
    # The ODE is autonomous. The stored state is used without projection.
    sol = solve_ivp(b.rhs, (0,24*b.T), ref['Y24'][j], method='DOP853',
                    t_eval=grid*b.T, rtol=rtol, atol=atol, max_step=b.T/128,
                    events=(radial,boundary))
    if not sol.success or len(sol.t)!=len(grid):
        raise RuntimeError(sol.message)
    r, _, norm, _, _ = den(b, sol.y.T)
    states = sol.y_events[0]
    radii = np.linalg.norm(states[:,:33],axis=1)
    m = int(radii.argmax())
    y = states[m]
    acc = b.rhs(sol.t_events[0][m],y)[33:]
    Ipp = b.T**2*(y[33:]@y[33:] + y[:33]@acc)
    if Ipp>=0 or radii[m]<max(r[0],r[-1],r.max()-1e-11):
        raise ValueError('Peak cross-check failed')
    rows.append(dict(run='z1_04230',tau_start=lo,tau_end=lo+24,rtol=rtol,atol=atol,
                  max_step_tau=1/128,nfev=sol.nfev,samples=len(r),
                  samples_at_least_99pct_of_full_coarse_peak=int(sum(R[orig]>=.99*R.max())),
                  peak_R_original=R[orig].max(),peak_R_grid256=r.max(),tau_grid256=lo+grid[r.argmax()],
                  radial_events=len(states),boundary_events=len(sol.t_events[1]),
                  peak_R_stationary=radii[m],tau_stationary=lo+sol.t_events[0][m]/b.T,
                  Ipp_stationary=Ipp,delta_R_stationary_vs_original=radii[m]-R[orig].max(),
                  margin_to_025=.25-radii[m],max_abs_delta_R_common=max(abs(r[::16]-R[orig])),
                  max_abs_delta_S_common=max(abs(norm[::16]/ref['N0']-ref['S'][orig]))))
    print(rows[-1],flush=True)
dest.mkdir(parents=True,exist_ok=True)
with (dest/'position_refine.csv').open('w',newline='',encoding='utf-8') as f:
    writer=csv.DictWriter(f,fieldnames=rows[0],lineterminator='\n')
    writer.writeheader()
    writer.writerows(rows)
