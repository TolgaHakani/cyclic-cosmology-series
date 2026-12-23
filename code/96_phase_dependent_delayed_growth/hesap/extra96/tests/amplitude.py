"""Map xi to the constrained initial norm; not an evolution or monotonicity proof."""
import os,sys,csv
from pathlib import Path
for key in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):os.environ[key]='1'
ix=Path(sys.argv[1]).resolve()
sys.path.insert(0,str(ix/'h96e_motion'))
from calc import Ground,initial,den
import numpy as np
b=Ground(s=.5,k=32,N=150,n=384)
rows=[]
for ph in [0,1]:
    vv=[]
    for xi in np.arange(3800,4401,5)*1.e-6:
        Y,z=initial(b,xi,0,slowphase=ph)
        N0=float(den(b,Y[None,:])[2][0])
        assert abs(N0-b.w[b.pos]*xi*np.hypot(1,z))<1.e-12
        row=dict(phase_pi=ph,xi=xi,N0=N0,z=z,absCF=abs(b.constraint(Y)))
        assert row['absCF']<1.e-14
        rows.append(row);vv.append(N0)
    s=np.diff(vv)/5e-6
    print(ph, min(s),max(s),len(vv))
with Path(__file__).with_suffix('.csv').open('w') as f:
    w=csv.DictWriter(f,fieldnames=list(rows[0])); w.writeheader();w.writerows(rows)
