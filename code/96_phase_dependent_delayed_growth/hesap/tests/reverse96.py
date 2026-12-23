"""Reversal audit with archived forward data and new backward windows.
Run from a fresh output directory:
python3 -B reverse96.py PATH_TO_EXTRACTED_IX PATH_TO_EXTRA96_TIME --jobs 2
Compile h96_flow/force.so first; use IX's original g++ command.
Inputs are read-only. No phase fitting, no constraint repair along the flow.
"""
import os, csv, sys, argparse
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
for k in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[k]='1'
import numpy as np
from scipy.integrate import solve_ivp

def flip(y):
    a=y.copy()
    a[...,33:]*=-1
    return a

def read(d,label):
    with np.load(Path(d)/(label+'.npz'),allow_pickle=False) as z:
        return {k:z[k] for k in z.files}

def task(pair):
    ix,d,tag,start,span=pair
    sys.path.insert(0,str(Path(ix).resolve()/'h96e_motion'))
    from calc import Ground
    b=Ground(s=.5,k=32,N=150,n=384)
    assert b.pos==3 and b.neg==0
    file=read(d,tag)
    tight=read(d,tag+'tight')
    opposite=read(d,tag.replace('plus','minus') if tag.startswith('plus') else tag.replace('minus','plus'))
    tau=file['t'];N0=float(file['N0']);xi=float(file['eps'])
    y=file['Y24'][0];yrev=opposite['Y24'][0]
    assert np.array_equal(flip(y),yrev) and np.array_equal(y,tight['Y24'][0])
    assert float(opposite['N0'])==N0 and float(opposite['eps'])==xi
    assert float(file['phase'])==(.5 if tag.startswith('plus') else -.5)
    def modes(a):
        return np.concatenate(((a[...,:33]@b.inv.T)*b.w,a[...,33:]@b.inv.T),axis=-1)
    def actions(a):
        m=modes(a)
        return (m[:33]**2+m[33:]**2)/(2*b.w)
    def norm(a):return np.linalg.norm(modes(a),axis=-1)/N0
    def derivative(a):
        # dS/d(t/T+) at t=0
        return b.T*(modes(a)@modes(b.rhs(0,a)))/(N0*N0)
    actionerr=np.max(abs(actions(y)-actions(yrev)))
    assert actionerr<1e-15 and abs(norm(y)-1)<1e-9 and abs(b.constraint(y))<1e-13
    S=file['S']
    cf=[];rhs=[];cfdiff=[];scheck=[];iderr=[]
    for z in [file,tight]:
        Y=z['Y24']
        assert len(Y)==45 and len(z['t'])==16897 and z['stops'].size==0
        assert np.max(abs(z['t']-np.arange(16897)/16))<1e-9
        cf.extend(abs(z['CF']))
        for a,s0,c0 in zip(Y,z['S'][::384],z['CF'][::384]):
            rhs.append(np.max(abs(b.rhs(0,flip(a))+flip(b.rhs(0,a)))))
            cfdiff.append(abs(b.constraint(a)-b.constraint(flip(a))))
            scheck.append(abs(norm(a)-s0))
            iderr.append(abs(b.constraint(a)-c0))
    assert max(rhs)<1e-12 and max(cfdiff)<1e-13 and max(scheck)<1e-7 and max(iderr)<1e-13
    def first(z):
        ind=np.flatnonzero(z['S']>2)
        return float(z['t'][ind[0]]) if ind.size else ''
    assert first(file)==first(tight)
    record=dict(tag=tag,xi=xi,phase_pi=float(file['phase']),N0=N0,period=b.T,
        action_err=actionerr,CF0=b.constraint(y),dS_dtau_0=derivative(y),
        opposite_slope_sum=derivative(y)+derivative(yrev),max_rhs_parity=max(rhs),
        max_CF_parity=max(cfdiff),max_CF_recompute_error=max(iderr),max_S_recompute_error=max(scheck),
        max_abs_CF_sampled=max(cf),M570=max(S[:570*16+1]),M1056=max(S),
        first_S_gt_2=first(file),peak_abs_forward_difference=max(abs(S-opposite['S'])),
        max_tolerance_difference=max(abs(S-tight['S'])))
    # Reflected archived state at start. At start=0 this is identically
    # the opposite initial condition. Later windows are LOCAL checks,
    # not an independent integration from t=0 to the onset region.
    pos=start*16;count=span*16+1
    a0=flip(file['Y24'][start//24])
    if start==0:assert np.array_equal(a0,yrev)
    u=np.arange(count)/16
    rt=5e-10
    def crossing(t,a):return norm(a)-2
    crossing.direction=1
    sol=solve_ivp(b.rhs,[0.,-span*b.T],a0,method='DOP853',rtol=rt,atol=xi*rt*1.e-3,
                  t_eval=-b.T*u,events=crossing)
    assert sol.success and len(sol.t)==count
    back=flip(sol.y.T)
    obs=norm(back);sref=S[pos:pos+count];rref=file['R'][pos:pos+count]
    nerror=max(abs(obs-sref))
    rerror=max(abs(np.linalg.norm(back[:,:33],axis=1)-rref))
    absc=max(abs(b.constraint(row)) for row in back)
    u2=start-sol.t_events[0]/b.T
    crossing_time=float(u2[0]) if len(u2) else ''
    t2=file['up2'][(file['up2']>=start)&(file['up2']<=start+span)]
    ref_time=float(t2[0]) if len(t2) else ''
    end_error=norm(back[-1]-file['Y24'][(start+span)//24]) if span%24==0 else ''
    window=dict(tag=tag,xi=xi,start=start,end=start+span,dtau=1/16,n=count,rtol=rt,
                max_reverse_S_err=nerror,max_reverse_R_err=rerror,max_CF_reverse=absc,
                state_error_N_over_N0=end_error,first_up2_reference=ref_time,first_up2_reverse=crossing_time)
    np.savez_compressed(tag+'_'+str(start)+'.npz',tau=start+u,S_reference=sref,S_reverse=obs,
                        R_reference=rref,R_reverse=np.linalg.norm(back[:,:33],axis=1),
                        start_reversed=a0,end_forward_reconstructed=back[-1],reverse_up2=u2)
    print(window,flush=True)
    assert nerror<1.e-5 and rerror<1.e-6 and absc<1e-11
    return record,window

def write(path,rows):
    with Path(path).open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=rows[0].keys());w.writeheader();w.writerows(rows)

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('ix');p.add_argument('time_dir')
    p.add_argument('--jobs',type=int,choices=(1,2,3,4),default=2)
    args=p.parse_args()
    tags=('plus','minus','plus423','minus423')
    work=[(args.ix,args.time_dir,t,552,24) for t in tags[2:]]
    work+=[(args.ix,args.time_dir,t,0,2) for t in tags]
    with ProcessPoolExecutor(args.jobs) as pool: pairs=list(pool.map(task,work))
    records={r['tag']:r for r,w in pairs}
    write('reverse_archive.csv',[records[t] for t in tags])
    write('reverse_windows.csv',[w for r,w in pairs])
    for t in tags:print(records[t],flush=True)
