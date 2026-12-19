"""Checks independent of the main pilot. Includes a censored-data stress test."""
from third_model import *
from itertools import product
# 1. Sum all likelihoods for equally likely bits, verify threshold and gain.
def decision(p):
    def joint(y,H):
        v=.5
        for i,u in enumerate(y):
            v=v*(p[i] if u==H else 1-p[i])
        return v
    return sum(np.maximum(joint(y,1),joint(y,0)) for y in product([0,1],repeat=len(p)))
rng=np.random.default_rng(84104)
r,s,t=np.sort(rng.random((3,10000)),axis=0)[::-1]
for l in (1,4,10,25):
    p=accur(np.array([r,s,t]),l)
    e=decision(p[:2])
    assert np.max(abs(e-p[0]))<2e-15
    assert np.max(abs(decision(p)-e-gain(r,s,t,l)))<2e-15
    h=threshold(r,s,l)
    x=(s/r)**l
    assert ((x>xlow(r,l))==(h<1)).all()
    z=.2*s**l*(1-.64*(r*s)**l)*np.maximum(0,(t/s)**l-h**l)
    assert np.max(abs(z-gain(r,s,t,l)))<1e-14
rows=[]
for r,s,t,l in [(.9,.8,.7,1),(.9,.8,.25,1),(.9,.4,.35,1),(.9,.8,.7,10)]:
    p=accur(np.array([r,s,t]),l)
    rows.append([l,r,s,t,*p,threshold(r,s,l),decision(p[:2]),decision(p),gain(r,s,t,l)])
save('example3','ell R S T3 a b d h correct2 correct3 gain',rows)
# 2. Exponential arrivals at rate 2, retaining the first million with R>=c.
# Determine eligibility by odds, and recompute gains from unscaled probabilities.
nmc=1000000
rng=np.random.default_rng(84105)
v=np.exp(-rng.exponential(.5,(4,1200000)))
r,u,v1,v2=v[:,v[0]>=c][:,:nmc]
assert len(r)==nmc
s=r*u
theory=read('design3')[:4]
rows=[]
for l,dct in zip((1,4,10,25),theory):
    a,b=accur(r,l),accur(s,l)
    dmin=a*(1-b)/(a*(1-b)+(1-a)*b)
    ok=b>dmin
    d1=accur(s*v1,l)
    d2=accur(s*v2,l)
    dpick=np.where((d1<=dmin)&(d2>dmin),d2,d1)
    dmax=np.maximum(d1,d2)
    def plus(d):
        return np.maximum(0.,(1-a)*b*d-a*(1-b)*(1-d))
    for key,arr in zip(('eligible','useful_P','useful_D_and_M','gain_P','gain_D','gain_M'),
                       (ok,d1>dmin,dmax>dmin,plus(d1),plus(dpick),plus(dmax))):
        exact=float(dct[key])
        se=arr.std(ddof=1)/np.sqrt(nmc)
        z=(arr.mean()-exact)/se
        # Calibration for high ell can round to 1/2. Classification for
        # extremely faint records must not rely on rounded odds.
        if key in ('eligible','useful_P','useful_D_and_M'):
            aa=.8*r**l;bb=.8*s**l
            def suff(b3):return b3*(1-aa*bb)>aa-bb
            arr=suff({'eligible':bb,'useful_P':bb*v1**l,'useful_D_and_M':bb*np.maximum(v1,v2)**l}[key])
            se=arr.std(ddof=1)/np.sqrt(nmc)
            z=(arr.mean()-exact)/se
        assert abs(z)<5,(key,l,z)
        rows.append([l,key,nmc,exact,arr.mean(),se,z])
save('mc3','ell quantity n analytic empirical standard_error z',rows)
print('Exponential arrivals, max |z|:',max(abs(row[-1]) for row in rows))
# 3. Paired relative censoring, all pairs retained. Coins unused outside ties.
rng=np.random.default_rng(84106)
r=np.sqrt(.09+.91*rng.random(nmc))
s=r*np.sqrt(rng.random(nmc))
h=threshold(r,s,1)
npair=250000
i=np.flatnonzero(h<1)[:npair]
j=np.flatnonzero(h>=1)[:npair]
assert len(i)==len(j)==npair
a,b,y=np.sqrt(rng.random((3,npair)))
coin=rng.integers(0,2,npair)
A=h[i]**2
res=[]
for cut in [0,.05,.1,.2,.3,.4,.5,.6,.7,.8,.9,1.]:
    L=np.minimum(1.,np.maximum(cut/s[i],cut/s[j]))
    for model,x in [('P',a),('D',np.where((a<=h[i])&(b>h[i]),b,a))]:
        sel=(s[i]*x>cut)&(s[j]*y>cut)
        tie=(x<=L)&(y<=L)
        wins=np.where(tie,coin,x>y)
        q=.5 if model=='P' else .5+.5*np.mean(A*(1.-np.maximum(A,L**2)))
        assert abs(wins.mean()-q)<.006
        res.append([model,cut,npair,sel.sum(),(x[sel]>y[sel]).mean() if sel.any() else '',
                    tie.mean(),wins.mean(),q,binom.sf(295,552,q)])
save('censor3','model T_floor pairs kept_naive naive_rate tie_rate corrected_rate expected_rate power_at_552',res)
# 4. Residual after projecting the first-order phase shift onto curvature.
res=[]
for row in read('input64',root/'data'):
    n=int(row['n'])
    w=weights(n)
    varz=np.dot(w,w)/2
    rem=np.sum((w-w.mean())**2)/2
    corr=w.sum()/np.sqrt(n*np.dot(w,w))
    assert abs(1-corr**2-rem/varz)<2e-15
    res.append([n,w.mean(),corr,rem/varz,np.sqrt(rem),np.sqrt(rem/(varz-rem))])
save('projection3','n mean_w corr_YZ residual_fraction residual_rms relative_calibration',res)
print('Checks of outcomes, paired censoring and physical projection passed.')
