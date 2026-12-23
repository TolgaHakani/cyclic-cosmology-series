"""Integrate 32-mode dynamics with five passive work variables in physical time.

Usage: python3 augmented.py IX_DIRECTORY k32
       python3 augmented.py IX_DIRECTORY k32matched
Then:  python3 report.py IX_DIRECTORY
The latter reads the two temporary NPZ files written next to this script.
Uses the original IX force.so. No file under IX is modified.
"""
import os
import sys
import csv
import time
from pathlib import Path
for key in ('OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'OMP_NUM_THREADS'):
    os.environ[key] = '1'
sys.dont_write_bytecode = True
out = Path(__file__).resolve().parent

def setup(ix):
    sys.path.insert(0, str(ix/'h96e_motion'))
    import calc
    return calc, calc.Ground(s=.5, k=32, N=150, n=384)

def config(ix, tag):
    assert tag in ('k32','k32matched')
    with (ix/'h96f_32'/'results'/(tag+'.csv')).open() as f:
        return next(csv.DictReader(f))

def run(ix, tag):
    calc, b = setup(ix)
    np = calc.np
    ref = config(ix, tag)
    eps = float(ref['eps'])
    y0, z = calc.initial(b, eps, 0., slowphase=float(ref['sl']))
    assert abs(z-float(ref['z'])) < 1.e-7
    rtol = 5.e-10
    atol = np.r_[np.full(66, eps*rtol*.001), np.full(5, 1.e-15)]
    t0 = time.monotonic()
    check = 0
    def rhs(t,y):
        nonlocal check
        if t >= check*b.T:
            print(tag, check, 'seconds', round(time.monotonic()-t0, 2), flush=True)
            check += 24
        U,d,c,G,ar,mn,J,r,L,p,H,v = b.props(y[:66])
        f = np.empty_like(y)
        f[:33] = y[33:66]
        f[33] = p - .5*J - r/6.
        f[34:66] = -3*H*v - np.linalg.solve(G,d+c+r*b.g+L*b.l)
        f[66:] = [-3*H*J, -r*(b.g@v), -L*(b.l@v), -H*r, 6*H*p]
        return f

    a = np.r_[y0,np.zeros(5)]
    assert np.max(abs(rhs(0.,a)[:66]-b.rhs(0.,y0))) < 1.e-15
    sol = calc.solve_ivp(rhs, (0.,1200*b.T), a, method='DOP853', rtol=rtol,
                         atol=atol, t_eval=np.linspace(0.,1200*b.T,19201))
    assert sol.success and sol.y.shape == (71,19201)
    Y = sol.y.T
    for j in range(0,len(Y),384):
        assert np.max(abs(rhs(0.,Y[j])[:66]-b.rhs(0.,Y[j,:66]))) < 1.e-15
    np.savez(out/(tag+'_work.npz'), tau=sol.t/b.T, Y=Y, nfev=sol.nfev,
             T=b.T, K=b.K, eps=eps, z=z, rtol=rtol, atol=atol)
    print(tag,'done', sol.nfev,'evaluations', round(time.monotonic()-t0, 2), flush=True)

if __name__ == '__main__':
    run(Path(sys.argv[1]).resolve(),sys.argv[2])
