"""32 retained modes, two spatial grids, 50 non-initial slices per grid.
python3 -B pointwise.py /path/to/IX [--compare /path/to/extra96]
NumPy, SciPy and g++ required. Rebuilds operators from read-only IX inputs.
The optional check uses already archived scale.csv and density.csv.
All maxima refer to sampled nodes. The source fit is for N^2 rho_extra.
No claim of global evolution or certified continuum error bounds.
"""
from pathlib import Path
from tempfile import TemporaryDirectory
import sys, os, shutil, subprocess, csv, argparse
for k in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):
    os.environ[k]='1'
sys.dont_write_bytecode=True
import numpy as np
dest=Path(__file__).resolve().parent

def read_index(file):
    with file.open(newline='') as fd:
        return {(a['run'],int(a['tau'])):a for a in csv.DictReader(fd)}

def write(file,rows):
    with (dest/file).open('w',newline='') as fd:
        w=csv.DictWriter(fd,fieldnames=list(rows[0]),lineterminator='\n')
        w.writeheader()
        w.writerows(rows)

def check(ix,tag,degree,nodes,ground,geom,old):
    b=ground(s=.5,k=32,N=degree,n=nodes)
    m=b.f.m
    with np.load(ix/'h96f_32/audit'/(tag+'.npz'),allow_pickle=False) as data:
        states=data['Y24']
        np.testing.assert_allclose(data['t'][::384],24*np.arange(51),atol=1.e-8,rtol=0)
    assert states.shape==(51,66)
    assert max(abs(states[0]-b.project(.004)[1]))<1.e-8
    w=m.w
    assert min(w)>0 and abs(w.sum()-1.)<1e-12
    Z=np.column_stack((np.ones(nodes),m.W,m.W**2))
    sqrtw=np.sqrt(w)
    qr=np.linalg.qr(sqrtw[:,None]*Z,mode='reduced')[0]
    rms=lambda v:np.sqrt(w@(v*v))
    sup=lambda v:float(np.max(abs(v)))
    out=[]
    for i,y in enumerate(states[1:],1):
        tau=24*i
        U,_,_,_,_,_,Jv,r,L,curv,H,v=b.props(y)
        CF=b.constraint(y)
        p,dp,ddp,u,du,nu,dnu,ddnu,X,dX=m.H@(b.q+y[1:33])
        pt,dpt,_,ut,_,nut,dnut,_,Xt,_=m.H@v
        f=np.arccos(m.z)+X/m.L
        df=(1+dX-X*m.Lchi/m.L**2)/m.L
        ft=Xt/m.L
        _,_,_,_,F,_,V,J,_=geom(np.cos(f),8.,.2)
        B=F*J**2
        A=B*df
        assert min(A)>0 and min(df)>0 and min(B)>0
        N=m.W*np.exp(p)
        a=m.A+dp
        d=m.D+dnu
        # D = N*C_M, computed first in expanded form. H cancels exactly.
        D=-3*dpt-dnut+(3*ut+nut)*a+(ut-nut)*d-A*ft
        delta=D/A
        dE=w@(B*delta*(ft+.5*delta))
        assert min(Jv+2*CF,Jv+2*dE)>0
        fac=np.sqrt((Jv+2*CF)/(Jv+2*dE))
        fnew=fac*(ft+delta)
        # Re-evaluate full Codazzi from k after rescaling the mode rates.
        pp,dpp,_,uu,_,vv,dvv,_,_,_=m.H@(fac*v)
        kx,kl,kp=(H+pp)/N,uu/N,vv/N
        dkx,dkp=dpp/N-a*kx,dvv/N-a*kp
        Gnl=-3*dkx-dkp+3*a*(kl-kx)+d*(kl-kp)
        Dnew=N*Gnl-A*fnew
        assert sup(Dnew/A)<1.e-12
        # Local Hamiltonian source reconstructed from the extrinsic trace.
        ap=m.A*(m.D-m.A)+ddp
        Kb=m.K-2*m.D*dnu-dnu**2-ddnu+du*d
        Rhalf=np.exp(-2*u)*(Kb-3*(ap+(d-du)*a)-6*a*a)
        rho_s=.5*(B*np.exp(-2*u)*df**2+F*np.exp(-2*nu)*(np.sin(f)/m.R)**2)+V
        kinK=.5*((3*kx+kl+kp)**2-3*kx**2-kl**2-kp**2)
        Y=N**2*(Rhalf+kinK-rho_s)+3*curv-.5*B*fnew**2
        # Check against the simplified Hamiltonian, independent of the fit.
        checkY=N**2*(Rhalf-rho_s)+3*(H**2+curv)-2*pp**2-.25*(uu-vv)**2-.5*B*fnew**2
        assert sup(checkY-Y)<1e-13 and abs(w@Y-r-L)<1e-12
        fit=qr@(qr.T@(sqrtw*Y))/sqrtw
        fit1=(w@(m.W**2*Y))/(w@m.W**4)*m.W**2
        res=Y-fit
        rel=rms(res)/rms(Y)
        assert sup((w*res)@Z)<1e-13
        assert rel<=rms(Y-fit1)/rms(Y)+1.e-12
        # Smooth two-source decomposition constructed separately on each slice.
        minus=(np.hypot(Y,1.e-4)-Y)/2
        plus=(np.hypot(Y,1.e-4)+Y)/2
        c=-L-w@minus
        wall,neg=plus+c,-minus-c
        assert min(c,min(wall),min(-neg))>0 and max(abs(w@wall-r),abs(w@neg-L))<1e-12
        if old:
            scale,den=(table[tag,tau] for table in old)
            assert abs(fac-float(scale['scale']))<1.e-8
            assert abs(rel-float(den['fraction_fit_residual']))<1.e-8
        out.append(dict(run=tag,degree=degree,nodes=nodes,tau=tau,min_A=min(A),
            min_df=min(df),pre_D_inf=sup(D),pre_D_over_A_inf=sup(delta),
            factor=fac,abs_factor_shift=abs(fac-1),
            rel_scalar_velocity_change=rms(np.sqrt(B)*(fnew-ft))/rms(np.sqrt(B)*ft),
            post_D_inf=sup(Dnew),post_D_over_A_inf=sup(Dnew/A),post_D_rms=rms(Dnew),
            post_CM_inf=sup(Dnew/N),mean_error=abs(w@Y-r-L),
            fit_W2_only=rms(Y-fit1)/rms(Y),fit_span_rel=rel,fit_span_inf=sup(res),
            fit_span_inf_rel=sup(res)/sup(Y),fit_span_ge_1pct=int(rel>=.01),
            split_inf=sup(Y-(wall+neg)),split_vs_Hamilton_inf=sup(checkY-(wall+neg)),
            split_slack=c))
    return out

def summarize(rows):
    result=dict(run=rows[0]['run'],count=len(rows),
        span_ge_1pct=sum(r['fit_span_ge_1pct'] for r in rows),
        W2_only_ge_1pct=sum(r['fit_W2_only']>=.01 for r in rows))
    for key in ('min_A','min_df','pre_D_inf','pre_D_over_A_inf','abs_factor_shift',
                'rel_scalar_velocity_change','post_D_inf','post_D_over_A_inf',
                'post_CM_inf','mean_error','fit_W2_only','fit_span_rel',
                'fit_span_inf_rel','split_inf','split_vs_Hamilton_inf','split_slack'):
        pick=min if key in ('min_A','min_df','split_slack') else max
        row=pick(rows,key=lambda item:item[key])
        result[key]=row[key]
        result[key+'_tau']=row['tau']
    result['span_at_1176']=rows[48]['fit_span_rel']
    return result

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('ix',type=Path)
    ap.add_argument('--compare',type=Path)
    a=ap.parse_args()
    ix=a.ix.resolve()
    old=[read_index(a.compare/s) for s in ['momentum/scale.csv','density/density.csv']] if a.compare else []
    with TemporaryDirectory(dir=dest) as tmp:
        root=Path(tmp)
        for name in ('h96_inner/dinamik.py','h96_inner/inner.py','h96_inner/ellipsoid.py',
                     'h96_flow/run.py','h96b_cycle/cycle.py','h96b_cycle/family_12_120.csv',
                     'h96d_balance/balance.py'):
            (root/name).parent.mkdir(exist_ok=True)
            shutil.copyfile(ix/name,root/name)
        subprocess.run(['g++','-O3','-std=c++17','-fPIC','-shared',ix/'h96_flow/force.cpp',
                        '-o',root/'h96_flow/force.so'],check=True)
        sys.path.insert(0,str(root/'h96d_balance'))
        from balance import Ground
        from ellipsoid import geom
        tables=[check(ix,tag,k,n,Ground,geom,old) for tag,k,n in [('k32',150,384),('k32fine',196,512)]]
        summaries=[summarize(t) for t in tables]
        for r in summaries:
            print(r)
        write('pointwise.csv',tables[0]+tables[1])
        write('pointwise_summary.csv',summaries)
if __name__=='__main__':
    main()
