"""Run python3 -B window_audit.py IX EXTRA96. Reads saved samples only.
IX is extracted H96_Dokuzuncu_Hesap, EXTRA96 contains scope/ and long64/.
"""
import csv,sys
from pathlib import Path
import numpy as np
ix=Path(sys.argv[1])/'h96f_32/audit'
extra=Path(sys.argv[2])
here=Path(__file__).resolve().parent
norm=np.linalg.norm
def dump(name,data):
    with (here/name).open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(data[0]),lineterminator='\n')
        w.writeheader(); w.writerows(data)
out=[]; traces=[]
for tag in ('k32','k32matched','z0_03920','z1_04220'):
    with np.load(ix/(tag+'.npz')) as r, np.load(extra/'long64'/('full64_'+tag+'.npz')) as q:
        t,s,b=q['t'],r['S'],q['S']
        assert len(t)==len(s)==len(b) and np.max(abs(t-r['t']))<1e-8
        assert np.array_equal(np.arange(len(t))/16,t)
        Uinv=np.linalg.inv(r['U']); w=r['w']; N0=float(r['N0'])
        assert N0==float(q['N0']) and float(q['delta'])==0
        y=r['Y24']; v=q['Y24']
        assert not np.any(v[0,33:65]) and not np.any(v[0,98:])
        assert np.max(abs(v[0,65:98]-y[0,33:]))<1e-14
        # Positions in 64 are absolute. Convert to the 32-mode origin by the
        # common initial condition, just as in extra96/long64/report.py.
        p=np.c_[v[:,:33]-v[0,:33]+y[0,:33],v[:,65:98]]
        def weighted(a):return np.c_[a[:,:33]@Uinv.T*w,a[:,33:]@Uinv.T]/N0
        z32,z64=weighted(y),weighted(p)
    ts=t[::384]
    S32,S64=norm(z32,axis=1),norm(z64,axis=1)
    assert np.max(abs(S32-s[::384]))<1e-10 and np.max(abs(S64-b[::384]))<1e-10
    assert min(S32)>0 and min(S64)>0
    # Decompose squared state separation into squared radial and directional parts.
    d=norm(z64-z32,axis=1)
    radial=abs(S64-S32)
    direction=np.sqrt(S32*S64)*norm(z64/S64[:,None]-z32/S32[:,None],axis=1)
    assert d[0]<1e-12 and np.max(abs(d-np.hypot(radial,direction)))<1e-12
    for tt,a,c,dr,di,dd in zip(ts,S32,S64,radial,direction,d):
        traces.append(dict(tag=tag,tau=tt,S32=a,S64proj=c,dRadial=dr,dDirection=di,dState=dd))
    diff=abs(b-s)
    hits=np.flatnonzero(s>2)
    cross=t[hits[0]] if len(hits) else np.inf
    peak=t[np.argmax(s)]
    rules=[('all',t>=0)]
    if len(hits):
        rules.extend([('before',t<cross),('last48',(t>=cross-48)&(t<cross)),('from',t>=cross)])
    rules.extend([('peak_pm12',abs(t-peak)<=12),('peak48',(t>=peak-24)&(t<peak+24))])
    if tag=='k32':
        with np.load(extra/'scope/residual_series.npz') as src:
            assert np.max(abs(t-src['t']))<1e-9
            high,low=src['high'],src['low']
    for name,sel in rules:
        j=sel[::384]; assert j.sum()
        k=np.flatnonzero(j)[np.argmax(d[j])]
        row=dict(tag=tag,window=name,first32=cross if len(hits) else '',peak32=peak,
                 nS=int(sum(sel)),nZ=int(sum(j)),dSmax=max(diff[sel]),dZmax=d[k],
                 at_dZmax=ts[k],radial_at_dZmax=radial[k],direction_at_dZmax=direction[k],
                 dir_fraction_sq=(direction[k]/d[k])**2 if d[k]>0 else '',
                 flips=int(np.sum((s[sel]>2)!=(b[sel]>2))),
                 margin=min(abs(s[sel]-2)-diff[sel]),
                 force_ratio=norm(high[sel])/norm(low[sel]) if tag=='k32' else '')
        out.append(row)
        print(tag,name,'nS,nZ',row['nS'],row['nZ'],'dS,dZ,tZ,dir2,flips,margin,force',
              *[format(row[x],'.8g') if row[x]!='' else '-' for x in
                ('dSmax','dZmax','at_dZmax','dir_fraction_sq','flips','margin','force_ratio')])
dump('windows3264.csv',out)
dump('states3264.csv',traces)
