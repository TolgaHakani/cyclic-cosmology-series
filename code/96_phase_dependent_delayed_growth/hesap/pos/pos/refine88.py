"""Independent local restarts on all candidate intervals of the IX k32 run.
Use python refine88.py /path/to/H96_Dokuzuncu_Hesap [output_directory].
Compile force.so per IX first. Reads only IX files. Requires numpy and scipy.
All coordinates are those of IX. The ODE time is physical. Output times are tau.
No projection, no concatenation of restarted states, no global error certificate.
"""
import os, sys, csv, time
from pathlib import Path
sys.dont_write_bytecode=True
for key in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[key]='1'
import numpy as np
from scipy.integrate import solve_ivp

E=1e-6
MU=.9
STAR=.25
LEVELS=[1,2,4,8,16,32,64,128,256]


def write(path, rows):
    with path.open('w',newline='',encoding='utf-8') as f:
        w=csv.DictWriter(f,fieldnames=rows[0],lineterminator='\n')
        w.writeheader()
        w.writerows(rows)


def bounds(m,Y,n):
    """Conditional radius bound. Assume b>=-1, G>=.9 I throughout and
    ||delta x||, T+ |delta H| <= E at every supplied node. Uniform physical step.
    """
    x,H=Y[:,:33],Y[:,33]
    d=m.T/(16*n)
    def avg(a): return .5*(a[:-1]+a[1:])
    R=np.linalg.norm(x,axis=1)
    b=avg(x[:,0])
    z=avg(x[:,1:]@m.g-x[:,0])
    dg=np.hypot(1.,np.linalg.norm(m.g))
    D=np.maximum(0,np.linalg.norm(np.diff(x,axis=0),axis=1)-2*E)
    C=m.kap*np.exp(2.)
    for i in range(4):
        M=np.maximum(H[:-1],-H[1:])+E/m.T+d*np.maximum(C,0.)
        L2=d*d*M*M+(2*d/MU)*(d*C-np.diff(H)+2*E/m.T)
        if np.any(M<0) or np.any(L2<D*D):
            raise ValueError('Inconsistent bounds')
        if i<3:
            C=np.minimum(C,m.kap*(np.exp(-2*b+2*E+d*M)-np.exp(z-dg*(E+.5*np.sqrt(L2)))))
    upper=avg(R)+E+.5*np.sqrt(np.diff(R)**2+L2-D*D)
    # Project the chord onto a fixed unit vector on each subinterval.
    # R>=p for p=unit dot x. The minimum of the projected envelope is analytic.
    u=x[:-1]+x[1:]
    u=u/np.linalg.norm(u,axis=1)[:,None]
    p0=np.sum(u*x[:-1],axis=1)
    p1=np.sum(u*x[1:],axis=1)
    lower=.5*(p0+p1)-E-.5*np.sqrt((p1-p0)**2+L2-D*D)
    if np.any(lower>np.minimum(R[:-1],R[1:])) or np.any(upper<np.maximum(R[:-1],R[1:])):
        raise ValueError('Envelope consistency')
    return lower,upper


def radial(t,y): return y[:33]@y[33:]
def wall(t,y): return np.linalg.norm(y[:33])-STAR


def solve(m,j,y0,rtol,cap):
    sol=solve_ivp(m.rhs,(0,m.T/16),y0,method='DOP853',rtol=rtol,
                  atol=.004*rtol*.001,max_step=m.T/cap,dense_output=True,events=(radial,wall))
    if not sol.success: raise ArithmeticError(sol.message)
    events=[]
    for typ in range(2):
        for t,y in zip(sol.t_events[typ],sol.y_events[typ]):
            deriv=m.T*radial(t,y)
            accel=m.T**2*(y[33:]@y[33:]+y[:33]@m.rhs(t,y)[33:])
            kind=('maximum' if accel<0 else 'minimum') if not typ else ('exit' if deriv>0 else 'entry')
            events.append(dict(j=j,kind=kind,tau=j/16+t/m.T,R=np.linalg.norm(y[:33]),
                               I_prime_tau=deriv,I_second_tau=accel,local_tau=t/m.T))
    return sol,sorted(events,key=lambda a:a['tau'])


def main():
    start=time.monotonic()
    ix=Path(sys.argv[1]).resolve()
    dest=Path(sys.argv[2]) if len(sys.argv)>2 else Path(__file__).resolve().parent
    dest.mkdir(exist_ok=True,parents=True)
    sys.path.insert(0,str(ix/'h96e_motion'))
    from calc import Ground
    m=Ground(s=.5,k=32,N=150,n=384)
    with np.load(ix/'h96f_32/results/k32.npz',allow_pickle=False) as a:
        Y,tau,known=a['Y'],a['t'],a['events']
    np.testing.assert_allclose(tau,np.arange(19201)/16,atol=1e-10,rtol=0)
    _,U=bounds(m,Y,1)
    R=np.linalg.norm(Y[:,:33],axis=1)
    ids=np.flatnonzero(U>=STAR)
    hidden=ids[np.maximum(R[ids],R[ids+1])<STAR]
    print('Candidates',len(ids),'ambiguous',hidden,flush=True)
    if (len(ids),len(hidden))!=(88,8): raise ValueError('Selection failed')
    walls=0
    all_events=[]; rows=[]; refined=[]; windows=[]
    for j in ids:
        a,ae=solve(m,j,Y[j],2e-10,64)
        b,be=solve(m,j,Y[j],2e-12,128)
        if [ev['kind'] for ev in ae] != [ev['kind'] for ev in be]:
            raise ValueError('Different root sequences')
        for p,q in zip(ae,be):
            q['delta_tau_vs_loose']=q['local_tau']-p['local_tau']
            q['delta_R_vs_loose']=q['R']-p['R']
            q['delta_tau_vs_archive']=''
            if q['kind'] in ('exit','entry'):
                q['delta_tau_vs_archive']=q['tau']-known[walls]
                walls+=1
            all_events.append(q)
        grid=np.linspace(0,m.T/16,257)
        A=a.sol(grid).T
        B=b.sol(grid).T
        end=B[-1]-Y[j+1]
        # Endpoints plus stationary points are extrema candidates for this numerical piece.
        candidates=[(j/16,R[j]),((j+1)/16,np.linalg.norm(B[-1,:33]))]
        candidates.extend((q['tau'],q['R']) for q in be if q['kind'] in ('maximum','minimum'))
        peak_t,peak=max(candidates,key=lambda z:z[1])
        lo_t,lo=min(candidates,key=lambda z:z[1])
        r=np.linalg.norm(B[:,:33],axis=1)
        if peak<r.max()-1e-12 or lo>r.min()+1e-12: raise ValueError('Stationary check failed')
        typ='inside' if j in hidden else 'outside' if min(R[j:j+2])>=STAR else 'straddling'
        row=dict(j=j,category=typ,tau0=j/16,tau1=(j+1)/16,R0=R[j],R1=R[j+1],
                 nfev_loose=a.nfev,nfev_tight=b.nfev,initial_bound=U[j],
                 N_wall=sum(q['kind'] in ('entry','exit') for q in be),
                 N_stationary=sum(q['kind'] in ('maximum','minimum') for q in be),
                 peak=peak,tau_peak=peak_t,low=lo,tau_low=lo_t,
                 delta_x_end=np.linalg.norm(end[:33]),scaled_delta_H_end=m.T*abs(end[33]),
                 scaled_delta_velocity_end=m.T*np.linalg.norm(end[33:]),
                 delta_x_solvers=np.linalg.norm(B[:,:33]-A[:,:33],axis=1).max(),
                 scaled_delta_H_solvers=m.T*abs(B[:,33]-A[:,33]).max(),
                 min_split='',bound_at_first_split='',lower256='',upper256='',
                 Ipp_17_min='',Ipp_17_max='',sufficient_Ipp_upper_strict='')
        if typ=='straddling':
            # Additional sufficient uniqueness condition with derivatives in tau.
            # Reversing time if needed preserves I''. This sampled range does not
            # bound the continuous supremum. Use the recorded outside radius.
            Ipp=np.array([m.T**2*(y[33:]@y[33:]+y[:33]@m.rhs(t,y)[33:])
                          for t,y in zip(grid[::16],B[::16])])
            row['Ipp_17_min']=min(Ipp)
            row['Ipp_17_max']=max(Ipp)
            row['sufficient_Ipp_upper_strict']=((max(R[j:j+2])-E)**2-STAR**2)*16**2
        # Retain both archived endpoints for the conditional bounds.
        B[-1]=Y[j+1]
        A[-1]=Y[j+1]
        for n in LEVELS:
            lb,ub=bounds(m,B[::256//n],n)
            la,ua=bounds(m,A[::256//n],n)
            if n==1: np.testing.assert_allclose(ub[0],U[j],atol=1e-14,rtol=0)
            undecided=np.flatnonzero((ub>=STAR)&(lb<=STAR))
            if typ!='straddling':
                signed_margin=STAR-max(ub) if typ=='inside' else min(lb)-STAR
                refined.append(dict(j=j,category=typ,n=n,tau_step=1/(16*n),
                                    max_U=max(ub),max_U_loose=max(ua),min_L=min(lb),min_L_loose=min(la),
                                    margin=signed_margin,inconclusive=len(undecided)))
                if signed_margin>0 and not row['min_split']:
                    row['min_split']=n
                    row['bound_at_first_split']=max(ub) if typ=='inside' else min(lb)
            if n==256:
                row['upper256']=max(ub)
                row['lower256']=min(lb)
                if typ=='straddling':
                    [event]=[q for q in be if q['kind'] in ('exit','entry')]
                    tau_lo=(j+undecided[0]/n)/16
                    tau_hi=(j+(undecided[-1]+1)/n)/16
                    if not tau_lo<=event['tau']<=tau_hi: raise ValueError('Missing event in window')
                    windows.append(dict(j=j,kind=event['kind'],tau_left=tau_lo,tau_right=tau_hi,
                                        tau_detected=event['tau'],width=tau_hi-tau_lo,n=n,
                                        subintervals_unresolved=len(undecided)))
        rows.append(row)
    if walls!=len(known):raise ValueError('Different crossing totals')
    write(dest/'local_intervals.csv',rows)
    write(dest/'events.csv',all_events)
    write(dest/'subdivision.csv',refined)
    write(dest/'crossing_windows.csv',windows)
    print('Elapsed',time.monotonic()-start,'sec',flush=True)
    print('Worst errors')
    for k in ('delta_x_end','scaled_delta_H_end','scaled_delta_velocity_end','delta_x_solvers','scaled_delta_H_solvers','peak','upper256'):
        print(k,max(r[k] for r in rows))
    for k in ('delta_tau_vs_loose','delta_R_vs_loose','delta_tau_vs_archive'):
        print(k,max(abs(p[k]) for p in all_events if p[k]!=''))
    print('Events',[(d,sum(p['kind']==d for p in all_events)) for d in ('entry','exit','maximum','minimum')])
    for row in rows:
        if row['category']=='inside': print(row['j'],row['peak'],row['min_split'],row['bound_at_first_split'],row['upper256'])
    print('Maximum crossing window',max(q['width'] for q in windows))
    strads=[r for r in rows if r['category']=='straddling']
    print('Ipp',min(r['Ipp_17_min'] for r in strads),max(r['Ipp_17_max'] for r in strads),
          'uniqueness threshold',min(r['sufficient_Ipp_upper_strict'] for r in strads))
    for typ in ('inside','outside'):
        for n in LEVELS:
            sub=[r for r in refined if r['n']==n and r['category']==typ]
            print(typ,n,'maxU',max(r['max_U'] for r in sub),'minL',min(r['min_L'] for r in sub),
                  'unresolved',sum(r['inconclusive'] for r in sub))
if __name__=='__main__': main()
