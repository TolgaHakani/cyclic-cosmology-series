"""Cosmic temperature tests, based on Hurier et al., A&A 561 A143, Tables 3 and 4.
Normal approximation in log temperature. Not a likelihood from sky maps.
Use only numpy, scipy and the input CSV. Scenarios are exploratory.
"""
from pathlib import Path
import csv
import numpy as np
from scipy.stats import chi2
from scipy.special import logsumexp
from scipy.integrate import quad
base=Path(__file__).resolve().parent
def csvout(name,rows):
    with (base/name).open('w',newline='',encoding='utf8') as f:
        w=csv.writer(f,lineterminator='\n')
        for row in rows:w.writerow([f'{x:.9f}' if isinstance(x,(np.floating,float)) else x for x in row])
def sq(C,y):return y@np.linalg.solve(C,y)
def nll(C,y):
    R=np.linalg.cholesky(C)
    u=np.linalg.solve(R,y)
    return np.log(np.diag(R)).sum()+.5*u@u
def ratios(C,y,x,s):
    a=sq(C,x);b=x@np.linalg.solve(C,y)
    ll=nll(C,y)
    R=nll(C+s*s*np.diag(x**2),y)-ll
    F=nll(C+s*s*np.outer(x,x),y)-ll
    alt=.5*(np.log1p(s*s*a)-(s*b)**2/(1+s*s*a))
    assert abs(F-alt)<1.e-10
    return R,F
def observation(Z,T,st,sy,ref=2.726,sT=.001,rho=1,method='log'):
    x=np.log1p(Z); t=ref*(1+Z)
    if method=='log':
        y=np.log(T/t)
        denom=T
    else:
        y=(T-t)/t
        denom=t
    u=sy/denom
    C=np.diag((st/denom)**2+(1-rho)*u*u)+rho*np.outer(u,u)+(sT/ref)**2*np.ones((len(x),len(x)))
    return C,y,x
C=.02**2*np.eye(3);x=np.array([.2,.4,.6]);y=np.array([.01,-.02,.03])
print('Blind illustration, log G/R, G/F, G/L',*['%.9f'%u for u in ratios(C,y,x,.1)],0)
z,count,T,st,sy=np.loadtxt(base/'bins.csv',delimiter=',',skiprows=1).T
print('Number of clusters, bins',int(count.sum()),len(z))
data=[['variant','n','s','beta_plus','se','Q0','tail','log_G_over_R','log_G_over_F','log_G_over_L']]
for mode,which,opt in [('main',z>0,{}),('z<=0.70',z<=.7,{}),('linear_temperature',z>0,dict(method='linear')),('fixed_T0',z>0,dict(sT=0)),('uncorrelated_sys_stress',z>0,dict(rho=0))]:
    C,y,x=observation(*[arr[which] for arr in (z,T,st,sy)],**opt)
    A=sq(C,x);B=x@np.linalg.solve(C,y)
    Q=sq(C,y)
    for s in [.005,.01,.02,.05,.10,.20]:
        R,F=ratios(C,y,x,s)
        data.append([mode,len(x),s,B/A,A**(-.5),Q,chi2.sf(Q,len(x)),R,F,0])
csvout('models.csv',data)
C,y,x=observation(z,T,st,sy)
A=sq(C,x);B=x@np.linalg.solve(C,y)
print('Main beta_plus, SE, Q0, tail', *(f'{v:.8f}' for v in [B/A,A**(-.5),sq(C,y),chi2.sf(sq(C,y),len(x))]))
for s in [.005,.01,.02,.05,.10,.20]:
    R,F=ratios(C,y,x,s)
    print('s, log G/R, G/F, log F/R',*(f'{v:.8f}' for v in [s,R,F,R-F]))
    # Independent marginalization over the single standard normal latent variable.
    K=quad(lambda u:np.exp(-.5*(u*u+sq(C,y-u*s*x)-sq(C,y)))/np.sqrt(2*np.pi),-12,12,epsabs=1e-12)[0]
    assert abs(F+np.log(K))<1e-9
    # R cross-check after whitening and diagonalising the perturbation.
    I=np.linalg.inv(np.linalg.cholesky(C))
    d,V=np.linalg.eigh(I@np.diag((x*s)**2)@I.T)
    assert abs(R-.5*np.sum(np.log1p(d)-(V.T@I@y)**2*d/(1+d)))<1e-9
def hinge(zc):
    v=np.maximum(x-np.log1p(zc),0.)
    a=sq(C,v);b=v@np.linalg.solve(C,y)
    val=ratios(C,y,v,.10)[1]
    return [zc,int((v>0).sum()),b/a if a else '',1/np.sqrt(a) if a else '',b*b/a if a else 0.,val]
trans=[['zc','n_before','beta_before','se','delta_Q_fixed_zc','log_L_over_transition_s0.10']]
for w in [0.,.1,.25,.4,.5,.7,.8,.972,1.,2.]:trans.append(hinge(w))
assert trans[-1][5]==0 and trans[-2][5]==0
csvout('onset.csv',trans)
for width in [.5,1.,2.]:
    ns=[256,512,1024]
    est=[]
    for n in ns:
        zs=(np.arange(n)+.5)*width/n
        est.append(np.log(n)-logsumexp([-hinge(k)[5] for k in zs]))
    assert abs(est[-2]-est[-1])<.0001
    print('Uniform zc width, log L over integrated transition',width,f'{est[-1]:.7f}')
print('All checks passed')
# Exact identity at the centres of bins: a linear ramp in local slope
# integrates to a rounded hinge; never use this to rule out a finite window.
def smooth(x,u,h):
    q=x-u
    return np.where(q<=-h,0.,np.where(q>=h,q,(q+h)**2/(4*h)))
u=np.log1p(.40)
h=.015
hard=np.maximum(x-u,0.)
soft=smooth(x,u,h)
assert np.array_equal(soft,hard)
print('Distances of the two closest data to hinge:',*(f'{q:.9f}' for q in np.sort(abs(x-u))[:2]))
print('z lower, upper for ramp',*(f'{q:.9f}' for q in np.expm1([u-h,u+h])))
print('Max ramp-step difference at observed centres',f'{np.max(abs(soft-hard)):.12f}')
print('Difference at the break for amplitude one',f'{smooth(u,u,h):.9f}')
assert abs(smooth(u,u,h)-h/4)<1.e-12
# Continuous-time lock with constant hazard. Verify survival and absorbing property.
rate=.2
for t in (0.,1.,5.,20.,50.):
    Q=np.array([[-rate,rate],[0.,0.]])
    from scipy.linalg import expm
    P=expm(t*Q)
    assert np.allclose(P,[[np.exp(-rate*t),-np.expm1(-rate*t)],[0,1]])
    print('time / absorbed from 0 / still absorbed from 1',t,f'{P[0,1]:.9f}',f'{P[1,1]:.9f}')
# One coefficient per local interval instead of independent net residuals.
w=np.diff(np.r_[0.,x])
B=np.tril(np.ones((len(x),len(x))))*w[None,:]
assert np.allclose(B@np.ones(len(x)),x)
for sig in (.01,.05,.1):
    score=nll(C+sig**2*(B@B.T),y)-nll(C,y)
    print('s / log L over integrated independent slopes',sig,f'{score:.9f}')
