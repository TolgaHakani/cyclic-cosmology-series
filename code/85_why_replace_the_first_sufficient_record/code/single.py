"""One observed arm per system. Ranks are the SQUARES of the persistence scores."""
from pathlib import Path
import csv
import numpy as np
from scipy.stats import binom
root=Path(__file__).resolve().parents[1]
out=root/'results'
def save(name,header,rows):
    with (out/(name+'.csv')).open('w',newline='') as f:
        w=csv.writer(f,lineterminator='\n');w.writerow(header.split())
        for row in rows:
            w.writerow([format(x,'.12g') if isinstance(x,(float,np.floating)) else x for x in row])
a,b=.09,.50
d=.08
N,k=1968,691
models=['J','D2','M','P']
rng=lambda seed:np.random.Generator(np.random.PCG64(seed))
def observe(x,y,arm,model):
    h=np.choose(arm,[a,b,1.])
    if model=='J':z=np.where(y>np.maximum(x,h),y,x)
    elif model=='D2':z=np.where((x<=h)&(y>h),y,x)
    elif model=='M':z=np.maximum(x,y)
    elif model=='P':z=x
    else:raise ValueError(model)
    return z,np.choose(arm,[z>b,z<=a,(a<z)&(z<=b)])
def ranks(phi):
    return tuple(2/np.pi*np.arcsin(np.minimum(1,np.abs(np.cos(phi-off)))) for off in (0,np.pi*d))
def first():
    # Generate the complete physical response using previously specified weights.
    with (root/'data'/'input64.csv').open() as f:
        row=next(r for r in csv.DictReader(f) if r['n']=='4')
    c,q,T,p=[float(row[s]) for s in ('c','b_over_1mc','d','p')]
    w=T+p*(q+(1-q)*c**np.arange(3,-1,-1))
    g=rng(85201)
    angle=g.uniform(0,2*np.pi,(N,4))
    same=g.random((N,3))<.8
    flip=g.integers(0,2,(N,3))
    for i in range(1,4):
        angle[:,i]=np.where(same[:,i-1],angle[:,i-1]+np.pi*flip[:,i-1],angle[:,i])
    wave=(np.exp(1j*angle)*w).sum(1)
    assert abs(wave).min()>1e-12
    x,y=ranks(np.angle(wave))
    arm=g.integers(0,3,N)
    rows=[]
    for m in models:
        z,success=observe(x,y,arm,m)
        if m=='J':
            save('single_observed','id arm rank hit',((i+1,int(arm[i]),z[i],int(success[i])) for i in range(N)))
        n=[(arm==i).sum() for i in range(3)]
        hits=[success[arm==i].sum() for i in range(3)]
        count=success.sum()
        rows.append([m,*n,*hits,count,binom.sf(count-1,N,1/3),int(count>=k)])
    save('single_first','model n_L n_H n_C hits_L hits_H hits_C total null_upper_tail reject',rows)
def repeats():
    g=rng(85202);totals=[]
    for _ in range(160):
        phi=g.uniform(0,2*np.pi,(50,N));x,y=ranks(phi)
        arm=g.integers(0,3,(50,N))
        totals.append(np.column_stack([observe(x,y,arm,m)[1].sum(axis=1) for m in models]))
    res=np.concatenate(totals)
    save('single_trials','J D2 M P',res)
    rows=[]
    for m,counts in zip(models,res.T):
        null=1/3
        prob=(1+d)/3 if m=='J' else null
        # At shift 2d=.16 no first rank <=a can move above b. D2 has equality.
        theo=binom.sf(k-1,N,prob)
        r=int((counts>=k).sum())
        assert abs(r/8000-theo)<6*np.sqrt(theo*(1-theo)/8000)
        rows.append([m,prob,theo,r,r/8000,counts.mean()])
    save('single_repeats','model hit_prob theoretical rejects_of_8000 frequency mean_count',rows)
def right_angle():
    # The score vector is rotated by a bounded uniform angle. No perturbation of choice.
    g=rng(85203);phi=g.uniform(0,2*np.pi,(8000,39))
    x=2/np.pi*np.arcsin(abs(np.cos(phi)));y=1-x
    control=g.random(x.shape)<.5
    noise=g.uniform(-1,1,x.shape)
    rows=[]
    for rho,N0 in ((0.,32),(.02,39)):
        rad=np.arcsin(rho);eta=2*rad/np.pi
        # Noisy complex measurement B*cos(rad)*exp[i(phi+noise*rad)] has norm error <=rho*B.
        noisy=phi+noise*rad
        xx=2/np.pi*np.arcsin(abs(np.cos(noisy)));yy=1-xx
        assert np.max(abs(x-xx))<=eta+5e-10
        for m in models:
            if m=='P':second=np.zeros_like(control)
            if m=='M':second=y>x
            if m=='D2':second=(~control)&(x<=a)&(y>a)
            if m=='J':second=(~control)&(y>np.maximum(a,x))
            obs=np.where(second,yy,xx)
            mark=np.where(control,(a+eta<obs)&(obs<b-3*eta),(a-eta<obs)&(obs<b-eta))
            take=(mark&(mark.cumsum(1)<=5))[:,:N0]
            passes=(take&control[:,:N0]).sum(1)==5
            q=(b-a-6*eta)/2
            lower=binom.sf(4,N0,q)
            assert binom.sf(4,N0-1,q)<.8<=lower
            if m=='J':
                assert not (mark&~control).any()
                assert passes.mean()>=lower-.03
            else:assert passes.mean()<=1/32+.015
            rows.append([rho,m,N0,eta,lower if m=='J' else '',passes.sum(),passes.mean()])
    save('right_angle','rho model N rank_bound power_floor_J rejects_of_8000 rate',rows)
if __name__=='__main__':
    first();repeats();right_angle()
