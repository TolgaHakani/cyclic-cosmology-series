"""Secondary algebra, measurement-noise checks and identifiability control."""
import math
import numpy as np
from scipy.stats import binom
from fractions import Fraction as F
import mpmath as mp
from scales import ds,gs,modes,save,rate,theory,pair,rngFor,q,s,a,h,sig,r
def quadrature():
    # X=(1-cos(xi))/sigma^2; Gauss quadrature for its actual law,
    # formed from high-precision moments using a Cholesky factor.
    mp.mp.dps=145
    u=mp.mpf('0.03')
    def ch(k):return mp.exp(-k*k*u*u/2)
    mom=[]
    for k in range(14):
        mom.append(mp.fsum((-1)**j*mp.binomial(2*k,k+j)*ch(j) for j in range(-k,k+1))/(2*u*u)**k)
    M=mp.matrix([[mom[i+j] for j in range(7)] for i in range(7)])
    M1=mp.matrix([[mom[i+j+1] for j in range(7)] for i in range(7)])
    inv=mp.cholesky(M)**-1
    x,Q=mp.eigsy(inv*M1*inv.T)
    angles=[mp.acos(1-u*u*t) for t in x]
    weights=[Q[0,j]**2 for j in range(7)]
    assert min(weights)>0 and max(angles)<mp.pi
    save('nodes','j angle_rad weight_per_sign',[[j+1,mp.nstr(ang,40),mp.nstr(w/2,40)] for j,(ang,w) in enumerate(zip(angles,weights))])
    def alt(k):return mp.fsum(w*mp.cos(k*t) for t,w in zip(angles,weights))
    errs=[abs(alt(k)-ch(k)) for k in range(15)]
    assert max(errs[:14])<mp.mpf('1e-80') and errs[14]>mp.mpf('1e-60')
    # Compare the accumulated coefficients directly, without using the closed form.
    rows=[]
    for d in ds:
        for g in gs:
            vals=[]
            for sign in [-1,1]:
                project=[sign]*d+[0]*g+[1]*d
                coeff=[sum(project[j+1:]) for j in range(len(project)-1)]
                target=2*sum(j*j for j in range(d))+(g+(1 if sign<0 else 2*d-1))*d*d
                assert max(map(abs,coeff))<=12 and sum(k*k for k in coeff)==target
                vals.append(mp.mpf('0.8')**abs(sum(project))*mp.fprod(alt(k) for k in coeff))
            D=mp.mpf('0.9')**(2*d)*(vals[0]-vals[1])/4
            B=mp.mpf('0.9')**(2*d)*(vals[0]+vals[1])/4
            z,w=theory('diffusion',d,g)
            assert abs(z-float(D))<1e-14 and abs(w-float(B))<1e-14
            rows.append([d,g,mp.nstr(D,20),mp.nstr(B,20),z,w])
    save('discrete','d g D_discrete B_discrete D_gaussian B_gaussian',rows)
    save('harmonics','k gaussian discrete abs_error',[[k,mp.nstr(ch(k),45),mp.nstr(alt(k),45),mp.nstr(errs[k],5)] for k in range(15)])
    print('Fourier order 0..13 max error',mp.nstr(max(errs[:14]),4),'order 14',mp.nstr(errs[14],4))
def G():
    # Each row of a model is (S,V), equally weighted and with Q=r/S, fixed Omega.
    R=F(18,25)
    rows=[]
    cases={'one':[(F(9,10),F(1))],'two':[(F(4,5),F(1)),(F(49,50),F(3,5))],
           'unseen':[(F(4,5),F(1)),(F(49,50),F(0))]}
    for tag,dist in cases.items():
        w=sum(v**4 for _,v in dist)
        def score(d):
            B=sum(v**4*(S**(2*d)+R**(2*d)) for S,v in dist)/4/len(dist)
            D=sum(v**4*(S**(2*d)-R**(2*d)) for S,v in dist)/4/len(dist)
            return (B+D)/(B-D)
        for d in (2,3):
            gd,g2=score(d),score(2*d)
            vgap=sum(v**4*((S/R)**(2*d)-gd)**2 for S,v in dist)/w
            assert g2-gd**2==vgap and ((vgap>0)==(tag=='two'))
            rows.append([tag,d,2*d,*map(float,[gd,g2,g2-gd**2,vgap])])
    save('G','model d double_d G_d G_double gap weighted_variance',rows)
def noisy():
    # Exploratory count-level replication, not a second phase simulator.
    n=131072; reps=20000
    cut=int(binom.isf(.05,n,.5))+1
    pws=[];counts=[]
    for i,m in enumerate(modes):
        p=.5+(pair(m,6,0)-pair(m,6,16))/4
        rng=rngFor(87960+i)
        draws=rng.binomial(n,p,reps)
        tail=binom.sf(cut-1,n,p)
        pws.append([m,87960+i,n,p,cut,tail,reps,(draws>=cut).mean(),math.sqrt(tail*(1-tail)/reps)])
        # Independent fair setting choices yield binomial counts for each (d,g).
        # T=D2(16)*D6(0)-D2(0)*D6(16). No log or division.
        D=np.array([theory(m,d,g)[0] for d,g in [(2,16),(6,0),(2,0),(6,16)]])
        probs=.5+D/4
        N=2000000
        rng2=rngFor(87970+i)
        sample=rng2.binomial(N,probs,(reps,4))
        z=4*(sample/N-.5)
        T=z[:,0]*z[:,1]-z[:,2]*z[:,3]
        exact=D[0]*D[1]-D[2]*D[3]
        var=(4-D**2)/N
        def prod(i,j):return var[i]*var[j]+D[i]**2*var[j]+D[j]**2*var[i]
        sd=np.sqrt(prod(0,1)+prod(2,3))
        counts.append([m,87970+i,N,reps,exact,sd,T.mean(),T.std(ddof=1),*np.quantile(T,[.025,.975]),(T>0).mean()])
        assert abs(T.mean()-exact)<6*sd/np.sqrt(reps)
    save('pair_repeats','model seed N p_plus cut power repeats reject_fraction mc_se',pws)
    save('four_counts','model seed per_cell repeats T_exact sd_exact mean_mc sd_mc q025 q975 fraction_positive',counts)
def match():
    alpha=-math.expm1(-h*3**2)/(1-s)
    rows=[]
    for d in ds:
        kr=-math.log1p(-alpha*(1-s))
        k=rate(theory('diffusion',d,0)[0],theory('diffusion',d,16)[0])
        assert (abs(kr-k)<1e-13)==(d==3)
        rows.append([d,alpha,kr,k,math.exp(-16*kr),math.exp(-16*k)])
    save('matched_rate','d a_redraw k_redraw k_diffusion relative_D_redraw relative_D_diffusion',rows)
if __name__=='__main__':
    quadrature();G();noisy();match()
