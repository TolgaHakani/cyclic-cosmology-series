"""Audit sampled residuals without advancing trajectories or projecting states.
Usage: python3 constraint_check.py PATH_TO_EXTRACTED_H96_Dokuzuncu_Hesap
Run from Ek_Kontrol with both check_*.csv and both check_*.npz in place.
The IX force.so must be built as in README. No data inside IX are modified.
"""
import os,sys,csv
from pathlib import Path
for k in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):os.environ[k]='1'
import numpy as np
ix=Path(sys.argv[1]).resolve()
src=Path(__file__).resolve().parent
sys.path.insert(0,str(ix/'h96e_motion'))
from calc import Ground
d=ix/'h96f_32'
def read(file):
    with open(file) as f:return list(csv.DictReader(f))
b=Ground(s=.5,k=32,N=150,n=384)
units=3*b.kap
checks=[]
def record(name,method,selection,cnt,absolute,threshold,source):
    print(name,method,selection,cnt,absolute,threshold,absolute/threshold)
    assert absolute < threshold
    checks.append(dict(run=name,method=method,selection=selection,n=cnt,max_abs_CF=absolute,relative_to_3kappa=absolute/units,budget=threshold,ratio=absolute/threshold,source=source))
for name in ('k32','k32matched'):
    u,=[r for r in read(d/'controls.csv') if r['name']==name]
    h,=[r for r in read(d/'summary.csv') if r['name']==name]
    l,=read(src/('check_'+name+'.csv'))
    z=np.load(d/'audit'/(name+'.npz'),allow_pickle=False)
    a=np.load(src/('check_'+name+'.npz'),allow_pickle=False)
    init=z['Y24'][0]
    w=z['w']; U=z['U']
    coor,vel=np.linalg.solve(U,init[:33]),np.linalg.solve(U,init[33:])
    act=(w[0]**2*coor[0]**2+vel[0]**2)/(2*w[0])
    budget=1e-3*abs(w[1]-2*w[0])*act
    assert np.isclose(budget,float(u['budget']),atol=0,rtol=1e-10)
    for method,t in [('DOP853',z),('LSODA',a)]:
        direct=max(abs(b.constraint(y)) for y in t['Y24'])
        assert len(t['Y24'])==51
        if method=='DOP853':
            sel= set(range(0,len(t['S']),16))|{int(t['S'].argmax()),int(t['R'].argmax())}
            cnt=len(sel)+len(t['ts'])
            mx=float(h['CFmax'])*units
            np.testing.assert_allclose(mx,float(u['maximum_CF_sample']),atol=0,rtol=1e-8)
        else:
            cnt=len(set(range(0,len(t['S']),16))|{int(t['S'].argmax())})
            mx=float(l['max_abs_CF_over_3kappa'])*units
        assert direct < budget
        record(name,method,'diagnostic',cnt,mx,budget,'summary.csv and controls.csv' if method=='DOP853' else 'check_'+name+'.csv')
        record(name,method,'common_24T',51,direct,budget,'recomputed on Y24')
        if name=='k32':
            assert t['S'][8354]<2<t['S'][8355]
            print('S(522.125), S(522.1875)',t['S'][8354:8356])
        else:assert np.max(t['S'])<2
    if name=='k32':
        full=np.load(d/'results/k32.npz',allow_pickle=False)
        vals=np.array([abs(b.constraint(y)) for y in full['Y']])
        assert len(vals)==19201
        print('dense grid argmax time:',full['t'][np.argmax(vals)])
        record(name,'DOP853','every_T_over_16',len(vals),max(vals),budget,'recomputed on Y')
with (Path.cwd()/'constraint_check.csv').open('w') as f:
    writer=csv.DictWriter(f,fieldnames=list(checks[0]))
    writer.writeheader();writer.writerows(checks)
