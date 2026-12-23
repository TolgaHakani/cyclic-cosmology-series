"""Compare integrated work with directly evaluated densities and archived IX data.

Run both augmented.py commands first, then python3 report.py IX_DIRECTORY.
Summary rows refer to each full run, integer.csv uses whole periods only.
The temporary <tag>_work.npz files are not needed to inspect the CSV outputs.
"""
import sys
sys.dont_write_bytecode = True
from pathlib import Path
import csv
from augmented import setup, config, out

ix = Path(sys.argv[1]).resolve()
calc,b = setup(ix)
np = calc.np
fields = ('E','rho','3H2','3K_a2','r','L')
terms = ('W_H','W_r','W_L','W_a','W_K')

def write(name, rows):
    with (out/name).open('w', newline='', encoding='utf8') as fp:
        w = csv.DictWriter(fp,fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)

def density_power(y):
    U,d,c,G,ar,mn,J,r,L,p,H,v = b.props(y)
    E = U+J/2
    return (E, E+r+L, 3*H**2, 3*p, r, L,
            -3*H*J, -r*(b.g@v), -L*(b.l@v), -H*r, 6*H*p)

def combine(work):
    h,r,l,a,k = work.T
    return np.column_stack((h+r+l,h+a,h+a+k,-k,a-r,-l))

def evaluate(tag):
    ref = config(ix, tag)
    with np.load(ix/'h96f_32'/'audit'/(tag+'.npz'), allow_pickle=False) as f:
        Rref, Sref, Y24, N0 = f['R'], f['S'], f['Y24'], float(f['N0'])
    with np.load(out/(tag+'_work.npz'),allow_pickle=False) as f:
        Y = f['Y']
        tau = f['tau']
        row = dict(tag=tag, phi_over_pi=float(ref['sl']), xi=float(f['eps']),
                   rtol=float(f['rtol']), atol_y=f['atol'][0], atol_W=f['atol'][-1],
                   nfev=int(f['nfev']), T=float(f['T']), K=float(f['K']), kappa=b.kap)
    assert Y.shape==(19201,71) and np.isfinite(Y).all()
    assert np.max(abs(tau-np.arange(len(Y))/16)) < 1.e-9
    y,W = Y[:,:66], Y[:,66:]
    assert np.max(abs(W[0]))==0
    R,_,N,_,_ = calc.den(b,y)
    S = N/N[0]
    assert abs(N[0]/N0-1)<1.e-8
    row.update(N0=N[0], Smax=S.max(), Send=S[-1], tauS=S.argmax()/16,
               Rmax=R.max(), max_abs_dS=np.max(abs(S-Sref)),
               max_abs_dR=np.max(abs(R-Rref)), end_abs_dS=abs(S[-1]-Sref[-1]),
               max_abs_dY24=np.max(abs(y[::384]-Y24)))
    values = np.array([density_power(state) for state in y])
    densities, powers = values[:,:6], values[:,6:]
    d = densities-densities[0]
    work = combine(W)
    residual = d-work
    CF = densities[:,2]+densities[:,3]-densities[:,1]
    row.update(max_CF_all=np.max(abs(CF))/(3*b.kap),
               max_CF_integer=np.max(abs(CF[::16]))/(3*b.kap),
               end_CF=CF[-1]/(3*b.kap))
    # Compare a posteriori Simpson quadrature on the same 16/T+ output grid.
    panels = (powers[:-2:2] + 4*powers[1::2] + powers[2::2])*(row['T']/48)
    simpson = np.vstack((np.zeros(5),panels.cumsum(axis=0)))[::8]
    qerror = d[::16]-combine(simpson)
    assert simpson.shape==W[::16].shape
    for j, name in enumerate(terms):
        row[name] = W[-1,j]
        row['max_abs_Simpson_minus_'+name] = np.max(abs(simpson[:,j]-W[::16,j]))
    curve = []
    for i in range(0,len(Y),16):
        item = dict(tag=tag, tau=i//16, S=S[i], R=R[i], CF_over_3kappa=CF[i]/(3*b.kap))
        item.update(zip(terms,W[i]))
        item.update(zip(fields,densities[i]))
        for j,name in enumerate(fields):
            item['res_'+name] = residual[i,j]
            item['Simpson_res_'+name] = qerror[i//16,j]
        curve.append(item)
    details = []
    for j,name in enumerate(fields):
        index = np.argmax(abs(residual[::16,j]))
        details.append(dict(tag=tag, field=name, initial=densities[0,j],
                            final=densities[-1,j], delta=d[-1,j], integrated=work[-1,j],
                            residual_end=residual[-1,j],
                            max_abs_res_integer=abs(residual[16*index,j]), tau_res_integer=index,
                            max_abs_res_all=np.max(abs(residual[:,j])),
                            max_abs_Simpson_res_integer=np.max(abs(qerror[:,j])),
                            min_integer=np.min(densities[::16,j]),
                            max_integer=np.max(densities[::16,j]),
                            max_abs_delta_integer=np.max(abs(d[::16,j])),
                            min_all=np.min(densities[:,j]), max_all=np.max(densities[:,j]),
                            at_Smax=densities[S.argmax(),j]))
    print(tag, row, flush=True)
    print(*details, sep='\n', flush=True)
    assert row['max_CF_all'] < 1.e-9
    assert row['max_abs_dS'] < 1.e-4 and row['max_abs_dY24'] < 1.e-5
    assert np.max(abs(residual)) < 1.e-10
    return row, details, curve

data = [evaluate(tag) for tag in ('k32','k32matched')]
assert abs(data[0][0]['N0']/data[1][0]['N0']-1) < 1.e-8
write('summary.csv',[a for a,b0,c in data])
write('balances.csv',[i for a,b0,c in data for i in b0])
write('integer.csv',[i for a,b0,c in data for i in c])
