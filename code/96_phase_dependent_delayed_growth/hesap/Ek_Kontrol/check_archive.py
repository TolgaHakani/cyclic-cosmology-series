"""Read both LSODA checks and compare them to the stored DOP853 traces.
Usage: python3 check_archive.py PATH_TO_H96_Dokuzuncu_Hesap.zip
No trajectories are evolved here.
"""
from zipfile import ZipFile
from io import BytesIO
from pathlib import Path
import csv,sys,numpy as np
base=Path(__file__).resolve().parent
def check(test,descr):
    if not test: raise ValueError(descr)
with ZipFile(sys.argv[1]) as z:
 for name in ('k32','k32matched'):
    with (base/('check_'+name+'.csv')).open() as f:
        c,=list(csv.DictReader(f))
    alt=np.load(base/('check_'+name+'.npz'),allow_pickle=False)
    orig=np.load(BytesIO(z.read('H96_Dokuzuncu_Hesap/h96f_32/audit/'+name+'.npz')),allow_pickle=False)
    t=alt['tau']; np.testing.assert_allclose(t,np.arange(19201)/16,rtol=0,atol=1e-11)
    np.testing.assert_allclose(t,orig['t'],rtol=0,atol=1.e-10)
    for path,k in [(orig,'DOP853'),(alt,'LSODA')]:
        vals=path['S']
        check(np.isfinite(vals).all() and abs(vals[0]-1)<1.e-12,name)
        check(abs(vals.max()-float(c['peak_'+k]))<1.e-12,k)
        above=np.flatnonzero(vals>2)
        check((str(float(t[above[0]])) if len(above) else '')==c['first_'+k],k)
        states=path['Y24']
        coor=states[:,:33]@np.linalg.inv(orig['U']).T*orig['w']
        rates=states[:,33:]@np.linalg.inv(orig['U']).T
        N=np.linalg.norm(np.c_[coor,rates],axis=1)
        np.testing.assert_allclose(N/float(c['N0']),vals[::384],atol=1.e-10,rtol=1.e-10)
    delta=alt['Y24']-orig['Y24']
    inv=np.linalg.inv(orig['U']).T
    dy=np.linalg.norm(np.c_[delta[:,:33]@inv*orig['w'],delta[:,33:]@inv],axis=1)/float(c['N0'])
    np.testing.assert_allclose(dy,alt['delta24'],rtol=1.e-8,atol=1.e-15)
    check(abs(max(abs(alt['S']-orig['S']))-float(c['max_abs_S_difference']))<1.e-14,name)
    print(name, 'PASS',len(t), 'samples, max absolute difference',max(abs(alt['S']-orig['S'])), 'peak difference',alt['S'].max()-orig['S'].max())
