"""Friedmann-constrained opposite-sign initial excitations at a static equilibrium."""
from pathlib import Path
import csv, os, sys
for key in ['OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS']:
    os.environ[key] = '1'
out = Path(__file__).resolve().parent
sys.path.insert(0, str(out.parent/'h96b_cycle'))
from cycle import Closed, Flow
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import root, brentq
from scipy.linalg import block_diag, eig

def write(name, rows):
    with (out/(name+'.csv')).open('w',newline='') as fp:
        w=csv.DictWriter(fp,fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)

class Ground:
    def __init__(self,s=0.5,k=12,N=120,n=256,dh=8.e-5):
        with (out.parent/'h96b_cycle'/'family_12_120.csv').open() as fp:
            ref=next(r for r in csv.DictReader(fp) if r['j']=='2' and r['coupled']=='1')
        D=self.D=float(ref['D'])
        La=self.La=s*float(ref['L'])
        self.k=k
        f=self.f=Flow(k,N,n)
        closed=Closed(f,2,float(ref['eps']))
        g=self.g=closed.g
        l=self.l=closed.l
        z=np.zeros(k)
        def fstat(q,details=False):
            U,d,_,G,ar,mn=f.evaluate(q,z)
            L=La*np.exp(q@l)
            r=-2*(U+L)
            eq=d+r*g+L*l
            if details:
                return r,L,G,ar,mn,eq
            return eq
        fit=root(fstat,z,tol=1.e-11,options=dict(eps=1.e-12))
        q=self.q=fit.x
        r,L,G,ar,mn,eq=fstat(q,True)
        assert r>0 and mn>0 and np.max(abs(eq))<1e-13
        self.maxeq=np.max(abs(eq))
        self.r=r
        self.L=L
        self.area=ar
        self.a=D*np.exp(g@q)/r
        kap=r/6.
        self.K=self.a**2*kap
        self.kap=kap
        # The Hessian of U is obtained with five-point differences on the gradient.
        H=np.empty((k,k))
        for i,delta in enumerate(dh*np.eye(k)):
            hm2,hm1,hp1,hp2=[f.evaluate(q+a*delta,z)[1] for a in (-2,-1,1,2)]
            H[:,i]=(hm2-8*hm1+8*hp1-hp2)/(12*dh)
        self.skewerr=np.max(abs(H-H.T))
        H=(H+H.T)/2+r*np.outer(g,g)+L*np.outer(l,l)
        X=self.X=block_diag(-6.,G)
        V=block_diag(-r,H)
        V[0,1:]=V[1:,0]=-r*g
        self.V=V
        lam,U=eig(V,X)
        assert np.max(abs(lam.imag))<1.e-10 and lam.real.min()>0
        idx=np.argsort(lam.real)
        U=U.real[:,idx]
        self.w=np.sqrt(lam.real[idx])
        sig=np.diag(U.T@X@U)
        self.sig=np.sign(sig)
        assert np.sum(sig<0)==1
        U=U/np.sqrt(abs(sig))[None,:]
        self.neg=np.flatnonzero(sig<0)[0]
        self.pos=np.argmax(np.where(sig>0,abs(U[3,:]),0.))
        U[:,self.neg]*=np.sign(U[0,self.neg])
        U[:,self.pos]*=np.sign(U[3,self.pos])
        self.U=U
        self.inv=self.sig[:,None]*(U.T@X)
        self.check=np.max(abs(self.inv@U-np.eye(k+1)))
        self.R=self.w[self.pos]/self.w[self.neg]
        self.T=2*np.pi/self.w[self.pos]

    def props(self,y):
        # y=(ln(a/a_*),delta Q,H,v) in original time units
        k=self.k
        b=y[0]
        dq=y[1:k+1]
        h=y[k+1]
        v=y[k+2:]
        U,d,c,G,ar,mn=self.f.evaluate(self.q+dq,v)
        J=v@G@v
        r=self.r*np.exp(self.g@dq-b)
        L=self.L*np.exp(self.l@dq)
        p=self.kap*np.exp(-2*b)
        return U,d,c,G,ar,mn,J,r,L,p,h,v

    def constraint(self,y):
        U,d,c,G,ar,mn,J,r,L,p,h,v=self.props(y)
        return 3*(h*h+p)-U-.5*J-r-L

    def turning(self,eps,z):
        x=eps*(self.U[:,self.pos]+z*self.R*self.U[:,self.neg])
        return np.concatenate((x,np.zeros_like(x)))

    def project(self,eps):
        # Vary only the negative-sign mode's turning-point amplitude
        z=brentq(lambda z:self.constraint(self.turning(eps,z)),.65,1.4,xtol=1e-14)
        return z,self.turning(eps,z)

    def rhs(self,t,y):
        U,d,c,G,ar,mn,J,r,L,p,h,v=self.props(y)
        f=np.empty_like(y)
        k=self.k
        f[:k+1]=y[k+1:]
        f[k+1]=p-.5*J-r/6.
        f[k+2:]=-3*h*v-np.linalg.solve(G,d+c+r*self.g+L*self.l)
        return f

    def diag(self,eps,Y):
        k=self.k
        p=Y[:,:k+1]@self.inv.T
        v=Y[:,k+1:]@self.inv.T
        E=(p*self.w)**2+v**2
        total=np.sum(E,axis=1)
        S=np.sqrt(total/(2*(eps*self.w[self.pos])**2))
        other=np.sum(E[:,np.delete(np.arange(k+1),[self.neg,self.pos])],axis=1)/total
        return S,other,E[:,1]/total

def initial(b):
    rows=[]
    for eps in (.004,.002,.001,.0005,.00025,.000125,.0000625):
        sing=b.constraint(b.turning(eps,0))
        pair=b.constraint(b.turning(eps,1))
        z,y=b.project(eps)
        F=b.constraint(y)
        rows.append(dict(eps=eps,Csingle=sing,Csingle_over_eps2=sing/eps**2,
                         Cpair=pair,Cpair_over_eps2=pair/eps**2,Cpair_over_eps3=pair/eps**3,
                         fscale=z,coeff_neg=z*eps*b.R,adjustment=eps*b.R*(z-1),
                         Cafter=F,absCafter_over_k3=abs(F)/(3*b.kap)))
    return rows

def integrate(b,eps,periods,tol,samples):
    z,y0=b.project(eps)
    # Use physical units and a uniform absolute floor relative to the seed.
    sol=solve_ivp(b.rhs,(0,periods*b.T),y0,method='DOP853',rtol=tol,atol=eps*tol*.001,
                  t_eval=np.linspace(0,periods*b.T,periods*samples+1))
    assert sol.success
    Y=sol.y.T
    S,other,low=b.diag(eps,Y)
    def obs(y):
        U,d,c,G,ar,mn,J,r,L,p,h,v=b.props(y)
        return [ar/b.area,mn,3*(h*h+p)-U-.5*J-r-L,np.linalg.eigvalsh(G)[0]]
    ar,mn,C,glow=np.array([obs(y) for y in Y]).T
    ratio=np.exp(Y[:,0])
    peak=np.argmax(S)
    desc=dict(eps=eps,periods=periods,tol=tol,samples=samples,nfev=sol.nfev,neg_adjust=z,
              S0=S[0],Smin=min(S),Smax=max(S),Send=S[-1],Smax_over_S0=S[peak]/S[0],tpeak=sol.t[peak]/b.T,
              other_max=max(other),low_max=max(low),higher_max=max(other-low),a_ratio_min=min(ratio),a_ratio_max=max(ratio),
              area_ratio_min=min(ar),area_ratio_max=max(ar),min_map=min(mn),min_G=min(glow),
              Cmax=max(abs(C)),Cmax_over_k3=max(abs(C))/(3*b.kap),Cmax_over_positive_energy=max(abs(C))/(.5*(eps*b.w[b.pos])**2))
    trace=[dict(eps=eps,t_over_Tp=t/b.T,a_ratio=a,area_ratio=A,S=s,other_share=o,low_share=l,C=c,min_map=m) for t,a,A,s,o,l,c,m in zip(sol.t,ratio,ar,S,other,low,C,mn)]
    return desc,trace,Y

def run():
    b=Ground()
    ref=Ground(dh=4.e-5)
    write('equilibrium',[dict(D=b.D,Lambda=b.La,K=b.K,a=b.a,kap=b.kap,Tplus=b.T,R=b.R,
          omega_minus=b.w[b.neg],omega_plus=b.w[b.pos],omega_low=b.w[1],
          force_error=b.maxeq,constraint_error=b.constraint(np.zeros(2*b.k+2)),
          orth_error=b.check,asymmetry=b.skewerr,max_dw=np.max(abs(ref.w-b.w)),dR=abs(ref.R-b.R),
          **{f'Q{i}':v for i,v in enumerate(b.q)})])
    write('spectrum',[dict(index=i,omega=w,signature=int(sig),dln_a=u[0],**{f'dQ{j}':v for j,v in enumerate(u[1:])})
                      for i,(w,sig,u) in enumerate(zip(b.w,b.sig,b.U.T))])
    write('initial',initial(b))
    rows=[];compare=[];traces=[]
    for ep in [.001,.002,.004]:
        base,t,Y=integrate(b,ep,128,2.e-9,32)
        print('base',base,flush=True)
        fine,t2,Y2=integrate(b,ep,128,3.e-11,64)
        print('fine',fine,flush=True)
        diff=abs(Y2[::2]-Y)
        check=dict(eps=ep,max_abs_dalpha=max(diff[:,0]),max_abs_dQ=np.max(diff[:,1:1+b.k]),
                   max_abs_dH=max(diff[:,1+b.k]),max_abs_dv=np.max(diff[:,2+b.k:]),
                   max_abs_dS=max(abs(u['S']-v['S']) for u,v in zip(t,t2[::2])),
                   change_Smax=abs(base['Smax']-fine['Smax']),
                   change_low_max=abs(base['low_max']-fine['low_max']))
        print('check',check,flush=True)
        rows.extend((base,fine))
        compare.append(check)
        traces.extend(t2[::4])
        write('runs',rows)
        write('comparison',compare)
        write('trace',traces)

if __name__=='__main__':
    run()
