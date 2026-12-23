"""Initial local exchange required in model A, and a held-out phase test.
Only the first slice of each phase is used. Near-zero velocities are set
to zero before imposing the local rest constraints. No later state is fit.
"""
from pathlib import Path
import os,sys,tempfile,csv
for key in ['OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS']:os.environ[key]='1'
import numpy as np
here=Path(__file__).resolve().parent
root=here.parent
ix=Path(sys.argv[1]).resolve()
sys.path.insert(0,str(root/'local'))
sys.path.insert(0,str(ix/'h96d_balance'))
import evolve
from balance import Ground
def Bf(m,y):
    f=m.chi+y[2*m.n:3*m.n]
    J,_,_,_,_,F,*_=evolve.geom(np.sin(f),np.cos(f))
    return F*J*J
def profile(m,y):
    v,w,f=y[3*m.n:6*m.n].reshape(3,-1)
    return 4*v*v+2*w*w+Bf(m,y)*f*f
def step(m,h):
    y=m.v0
    k=m.rhs(0,y)
    l=m.rhs(h/2,y+h*k/2)
    u=m.rhs(h/2,y+h*l/2)
    v=m.rhs(h,y+h*u)
    z=y+h*(k+2*l+2*u+v)/6
    return m.rhs(h,z,detail=True)['transfer']/h
def seed(tmp,name,N,n):
    g=Ground(s=.5,k=32,N=N,n=n)
    y=np.load(ix/'h96f_32/audit'/(name+'.npz'))['Y24'][0].copy()
    tiny=np.max(abs(y[33:]))
    assert tiny<1e-18
    y[33:]=0.
    *_,J,r,L,K,H,v=g.props(y)
    co=g.f.m.U@(g.q+y[1:33])
    params=np.array([r,L,K,g.T,g.a*np.exp(y[0])])
    if name!='k32matched':
        ref=np.load(root/'local'/(name+'.npz'))
        np.testing.assert_allclose(params,ref['params'],atol=1e-12,rtol=1e-10)
        np.testing.assert_allclose(co,ref['coeff'],atol=1e-11,rtol=1e-9)
    np.savez(tmp/(name+'.npz'),coeff=co,params=params)
    return tiny
rows=[]
roots=[]
curves=[]
candidates=[]
from scipy.fft import dct
with tempfile.TemporaryDirectory() as temp:
    evolve.base=Path(temp)
    tiny={key:seed(evolve.base,key,150 if key!='k32fine' else 196,384 if key!='k32fine' else 512) for key in ('k32','k32matched','k32fine')}
    for n in (384,512,768):
        for name in ('k32','k32matched','k32fine'):
            m=evolve.World(n,tag=name); norm=lambda v:np.sqrt(m.w@(v*v))
            y=m.v0;N=m.W*np.exp(m.p0)
            assert np.ptp(N)>.3 and m.r0>0
            a,s,f=m.rhs(0,y)[3*n:6*n].reshape(3,n)
            Q=4*a*a+2*s*s+Bf(m,y)*f*f
            target=-6*(Q-m.w@Q)
            # Test the actual local two-coefficient law. A second
            # diagnostic relaxes it by allowing arbitrary mean removal.
            # Signs on either side of a root of the initial p acceleration.
            # Linear interpolation is a diagnostic, not interval proof.
            for idx in np.flatnonzero(a[:-1]*a[1:]<0):
                t=-a[idx]/(a[idx+1]-a[idx])
                # A derivative envelope for the finite cosine interpolant
                # on the complete root bracket, without interval rounding.
                coef=dct(target,type=2)/(n*1.)
                D=np.arange(n)@abs(coef)
                low=min(target[idx],target[idx+1])-np.pi/(2*n)*D
                rgrid=np.linspace(m.chi[idx],m.chi[idx+1],257)
                M=np.cos(np.outer(rgrid,np.arange(n)))
                M[:,0]*=.5
                low=(M@coef).min()-np.pi/(512*n)*D
                assert low>1.e-7
                pc=M@(dct(a,type=2)/n)
                assert pc[0]*pc[-1]<0
                roots.append(dict(tag=name,n=n,chi=(m.chi[idx]+t*np.pi/n),
                  chi_lo=m.chi[idx],chi_hi=m.chi[idx+1],a_lo=a[idx],a_hi=a[idx+1],D=D,interp_min=low,
                  target_lo=target[idx],target_hi=target[idx+1],
                  at_root=target[idx]+t*(target[idx+1]-target[idx])))
            X=np.column_stack([m.r0*a,(y[6*n:7*n]-m.r0)*a])
            Xc=X-m.w@X
            fit=lambda x:np.linalg.lstsq(np.sqrt(m.w)[:,None]*x,np.sqrt(m.w)*target,rcond=None)[0]
            if name=='k32':
                coeff=fit(X)
                cc=fit(Xc)
            if n==768 and name!='k32fine':
                curves.extend(dict(tag=name,chi=ch,required=g,predicted=d,p_acceleration=aa)
                   for ch,g,d,aa in zip(m.chi,target,X@coeff,a))
            err=norm(X@coeff-target)/norm(target)
            erc=norm(Xc@cc-target)/norm(target)
            # Smooth extra velocity terms, sin(f) df/dt = -d cos(f)/dt.
            Den=np.column_stack([np.full(n,m.r0),y[6*n:7*n]-m.r0])
            vals={'p':X,'p_s':np.column_stack([X,Den*s[:,None]]),
            'p_s_f':np.column_stack([X,Den*s[:,None],Den*(np.sin(m.chi+y[2*n:3*n])*f)[:,None]])}
            if name=='k32':
                X0={k0:np.sqrt(m.w)[:,None]*V/norm(target) for k0,V in vals.items()}
                t0=np.sqrt(m.w)*target/norm(target)
            if name=='k32matched':
                for k0,V in vals.items():
                    multi=np.vstack([X0[k0],np.sqrt(m.w)[:,None]*V/norm(target)])
                    tb=np.r_[t0,np.sqrt(m.w)*target/norm(target)]
                    joint=np.linalg.lstsq(multi,tb,rcond=None)[0]
                    errors=multi@joint-tb
                    print(n,k0,np.linalg.norm(errors)/np.sqrt(2))
                    row=dict(n=n,phase='pooled',model=k0,
                        rel=np.linalg.norm(errors)/np.sqrt(2),refit='',mean_rel='',condition=np.linalg.cond(multi),
                        **{'coeff'+str(i):v for i,v in enumerate(np.pad(joint,(0,6-V.shape[1])))})
                    candidates.append(row)
            if name=='k32':models={k0:fit(V) for k0,V in vals.items()}
            for k0,V in vals.items():
               pr=V@models[k0]
               candidates.append(dict(n=n,phase=name,model=k0,
                 rel=norm(pr-target)/norm(target),refit=norm(V@fit(V)-target)/norm(target),
                 mean_rel=abs(m.w@pr)/norm(target),condition=np.linalg.cond(np.sqrt(m.w)[:,None]*V),
                 **{'coeff'+str(i):v for i,v in enumerate(np.pad(models[k0],(0,6-V.shape[1])))}))
            h=2.e-4
            z=step(m,h);z2=step(m,h/2)
            rows.append(dict(tag=name,n=n,max_velocity_removed=tiny[name],range_N=np.ptp(N),T2_mean=m.w@Q,
                rms_T2_nonuniform=norm(Q-m.w@Q),exchange_derivative=norm(target),
                lam_r=coeff[0],lam_L=coeff[1],relative_error=err,refit_error=norm(X@fit(X)-target)/norm(target),
                centered_error=erc,rel_h=abs(z/norm(target)-1),rel_half=abs(z2/norm(target)-1)))
            assert abs(z2/norm(target)-1)<1.e-5 and err>0.01
        for t,tag in ((120,'x'),(340,'more_x')):
            m=evolve.World(n)
            y=np.load(root/'local/out'/(tag+str(n)+'.npz'))['last']
            Q=profile(m,y)
            print('spread T',n,t,np.ptp(Q),norm(Q-m.w@Q))
            assert norm(Q-m.w@Q)>1.e-10
with (here/'exchange.csv').open('w') as f:
    w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)


with (here/'exchange_roots.csv').open('w') as f:
    w=csv.DictWriter(f,fieldnames=list(roots[0]));w.writeheader();w.writerows(roots)

with (here/'exchange_curves.csv').open('w') as f:
    w=csv.DictWriter(f,fieldnames=list(curves[0]));w.writeheader();w.writerows(curves)

with (here/'models.csv').open('w') as f:
    w=csv.DictWriter(f,fieldnames=list(candidates[0]));w.writeheader();w.writerows(candidates)
