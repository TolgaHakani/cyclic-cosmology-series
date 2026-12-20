"""H87-09. Simulate phases one physical step at a time. See PLAN.md."""
import csv, math
from pathlib import Path
import numpy as np
from scipy.stats import binom
from functools import lru_cache
OUT=Path(__file__).resolve().parents[1]/'results'
OUT.mkdir(exist_ok=True)
r,s,q,sig,tau,a=.72,.9,.8,.03,.03,.5
ds=(2,3,4,6)
gs=(0,4,8,16,32)
modes=('hold','redraw','flip','diffusion','stationary')
h=sig**2/2
def save(name,header,rows):
    with (OUT/(name+'.csv')).open('w',newline='') as f:
        w=csv.writer(f,lineterminator='\n'); w.writerow(header.split())
        for row in rows:
            w.writerow([format(x,'.12g') if isinstance(x,(float,np.floating)) else x for x in row])
def rngFor(seed): return np.random.Generator(np.random.PCG64(seed))
def omega(u):
    return 2*np.arctan((1-q)/(1+q)*np.tan(u/2))
def paths(mode,rng,n,times):
    # Auxiliary angle u is required only for the stationary slowly moving control.
    phi=rng.uniform(-np.pi,np.pi,n)
    u=rng.uniform(-np.pi,np.pi,n)
    om=omega(u)
    t={0:phi.copy()}
    for j in range(1,max(times)+1):
        reset=rng.random(n)>=s
        k=reset.sum()
        phi+=om
        phi[reset]=rng.uniform(-np.pi,np.pi,k)
        if mode=='redraw':
            change=reset & (rng.random(n)<a)
            om[change]=omega(rng.uniform(-np.pi,np.pi,change.sum()))
        elif mode=='flip':
            om[reset & (rng.random(n)<a/2)]*=-1
        elif mode=='diffusion':
            om+=rng.normal(0,sig,n)
        elif mode=='stationary':
            u[reset]+=rng.normal(0,tau,k)
            om[reset]=omega(u[reset])
        if j in times:t[j]=phi.copy()
    return t
@lru_cache(None)
def weights(d,L=512):
    # Taylor series of ((q+z)/(1+q*z))**d on the unit circle.
    c=np.r_[q,(1-q*q)*(-q)**np.arange(L)]
    w=np.array([1.])
    for _ in range(d): w=np.convolve(w,c)[:L+1]
    assert abs(w[0]-q**d)<1e-14 and abs(np.dot(w,w)-1)<1e-12
    return w[1:]**2
def sq(d):return (d-1)*d*(2*d-1)//6
def theory(m,d,g):
    z=s**(2*d)/4
    D0=z*(1-q**(2*d))
    C=r**(2*d)/2
    if m=='diffusion':
        minus=np.exp(-h*(2*sq(d)+(g+1)*d*d))
        plus=q**(2*d)*np.exp(-h*(sq(2*d)+g*d*d))
        return z*(minus-plus),z*(minus+plus)
    if m=='stationary':
        def calc(L):
            lam=s+(1-s)*np.exp(-.5*tau*tau*np.arange(1,L+1)**2)
            return z*(weights(d,L)@lam**g)
        D=calc(512)
        assert abs(D-calc(256))<1e-13
    else:
        D=D0*(1-a*(1-s))**(0 if m=='hold' else g)
    return D,C+(D0 if m=='flip' else D)
def pair(m,d,t):return r**d/2*(np.exp(-h*(sq(d)+t*d*d)) if m=='diffusion' else 1.)
def rate(x,y):
    assert min(x,y)>0
    return np.log(x/y)/16
def summary(total,cross,n):
    mu=total/n
    covariance=(cross-n*np.outer(mu,mu))/(n*(n-1))
    return mu,covariance
def delta_se(cov,grad):
    return np.sqrt(max(0.,grad@cov@grad))
def main():
    curve=[];slopes=[];pairs=[];cont=[];diag=[];raw=[]
    N=2000000;batch=50000
    times={z for d in ds for g in gs for z in [d,d+g,2*d+g,16,16+d]}
    # 4 d-values times 12 quantities (D,B at 5 delays and two time-shifted pairs).
    size=len(ds)*(len(gs)*2+2)
    for i,m in enumerate(modes):
        seed=87910+i
        rng=rngFor(seed)
        tot=np.zeros(size);cross=np.zeros((size,size))
        for _ in range(N//batch):
            t=paths(m,rng,batch,times)
            vals=np.empty((size,batch))
            for j,d in enumerate(ds):
                X=t[d]-t[0]
                sx=.5*np.sin(X);cx=.5*np.cos(X)
                for k,g in enumerate(gs):
                    Y=t[2*d+g]-t[d+g]
                    vals[12*j+2*k]=sx*np.sin(Y)
                    vals[12*j+2*k+1]=cx*np.cos(Y)
                vals[12*j+10]=cx
                vals[12*j+11]=.5*np.cos(t[16+d]-t[16])
            tot+=vals.sum(axis=1)
            cross+=vals@vals.T
        mu,cov=summary(tot,cross,N);se=np.sqrt(np.diag(cov))
        zs=[];grads=[];ks=[];exact=[]
        for j,d in enumerate(ds):
            b=12*j
            for k,g in enumerate(gs):
                D,B=theory(m,d,g)
                idx=b+2*k
                zD=(mu[idx]-D)/se[idx];zB=(mu[idx+1]-B)/se[idx+1]
                zs.extend([abs(zD),abs(zB)])
                curve.append([m,seed,N,d,g,D,mu[idx],se[idx],zD,B,mu[idx+1],se[idx+1],zB])
            for l,label in enumerate(['D','B','A']):
                if l<2:
                    idx=[b+l,b+6+l,b+8+l]
                    th=[theory(m,d,g)[l] for g in (0,16,32)]
                else:
                    idx=[b+10,b+11]
                    th=[pair(m,d,t0) for t0 in (0,16)]
                x,y=idx[:2]
                k0=rate(mu[x],mu[y]); kt=rate(*th[:2])
                grad=np.zeros(size);grad[x]=1/(16*mu[x]);grad[y]=-1/(16*mu[y])
                e=delta_se(cov,grad)
                zs.append(abs(k0-kt)/e)
                slopes.append([m,label,d,kt,k0,e,k0-1.96*e,k0+1.96*e,cov[x,y]/se[x]/se[y]])
                if l==0:
                    grads.append(grad);ks.append(k0);exact.append(kt)
                    z=idx[2]
                    grad2=grad.copy();grad2[y]*=2;grad2[z]=1/(16*mu[z])
                    diag.append([m,d,kt,rate(*th[1:]),k0,rate(mu[y],mu[z]),k0-rate(mu[y],mu[z]),delta_se(cov,grad2)])
                if l==2:
                    zs.extend([abs(mu[jj]-p)/se[jj] for jj,p in zip(idx,th)])
                    pairs.append([m,d,th[0],mu[x],se[x],th[1],mu[y],se[y],mu[x]-mu[y],np.sqrt(cov[x,x]+cov[y,y]-2*cov[x,y])])
            # Fit-free contrasts across scales with the full cross-schedule covariance.
        for x,y in [(0,2),(1,3),(0,3)]:
            for factor in (1,(ds[y]/ds[x])**2):
                err=delta_se(cov,grads[y]-factor*grads[x])
                c=ks[y]-factor*ks[x];ct=exact[y]-factor*exact[x]
                cont.append([m,ds[x],ds[y],factor,ct,c,err,c-1.96*err,c+1.96*err])
                zs.append(abs(c-ct)/err)
        print(m,'max abs standardized residual',max(zs),flush=True)
        assert max(zs)<6
        # Fresh random assignment for an implementable pair-only test; one sign per history.
        n=131072; sd=87940+i;gen=rngFor(sd)
        arm=gen.integers(0,2,n)
        t=paths(m,gen,n,{6,16,22})
        u=np.where(arm==0,t[0],t[16]); w=np.where(arm==0,t[6],t[22])
        out=(1-2*arm)*np.where(2*gen.random(n)<1+np.cos(u),1,-1)*np.where(2*gen.random(n)<1+np.cos(w),1,-1)
        cut=int(binom.isf(.05,n,.5))+1
        assert binom.sf(cut-1,n,.5)<=.05<binom.sf(cut-2,n,.5)
        p=.5+(pair(m,6,0)-pair(m,6,16))/4
        hits=int((out==1).sum())
        raw.append([m,sd,n,int(arm.sum()),hits,cut,int(hits>=cut),p,binom.sf(cut-1,n,p),binom.sf(hits-1,n,.5)])
    save('curves','model seed histories d g D_exact D_mc D_se D_z B_exact B_mc B_se B_z',curve)
    save('rates','model stat d k_exact k_mc k_se low95 high95 corr_paired',slopes)
    save('pairs','model d A0_exact A0_mc A0_se A16_exact A16_mc A16_se delta_mc delta_se',pairs)
    save('contrast','model d1 d2 multiplier exact estimate se low95 high95',cont)
    save('curvature','model d early_exact late_exact early_mc late_mc difference_mc difference_se',diag)
    save('raw_pair','model seed N N_late K cut reject p_plus exact_reject_prob p_under_null',raw)
if __name__=='__main__':main()
