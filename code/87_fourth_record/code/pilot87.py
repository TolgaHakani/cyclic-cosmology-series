"""Artificial signs from the phases, one arm and one outcome per history."""
import numpy as np
from scipy.stats import binom
from check87 import save,fs
N=1024
cut=int(binom.isf(.05,N,.5))+1
assert binom.sf(cut-1,N,.5)<=.05<binom.sf(cut-2,N,.5)
def draw(r,s,v,d,n,rng):
    q=r/s
    phi=rng.uniform(-np.pi,np.pi,n)
    u=rng.uniform(-np.pi,np.pi,n)
    omega=2*np.arctan((1-q)/(1+q)*np.tan(u/2))
    # Poisson-kernel frequencies. Setting q=1 gives identically zero.
    arm=rng.integers(0,2,size=n,dtype=np.int64)
    z=1-2*arm
    outputs=[]
    for j in range(4):
        if j:
            # Uniform draws erase the previous phase, but not omega.
            for k in range(d):
                keep=rng.random(n)<s
                phi=np.where(keep,phi+omega,rng.uniform(-np.pi,np.pi,n))
        if j==0:proj=np.sin(phi)
        elif j==1:proj=np.cos(phi)
        elif j==2:proj=np.where(arm==0,np.sin(phi),np.cos(phi))
        else:proj=np.where(arm==0,np.cos(phi),np.sin(phi))
        x=np.where(2*rng.random(n)<1+v*proj,1,-1)
        z=z*x;outputs.append(x)
    return arm,np.stack(outputs),z
def run():
    settings=[(.8,.8,1,4),(.8,1,1,4),(.8,.9,1,4),(.8,1,.8,4),(.8,1,1,1),(.72,.9,1,1)]
    rows=[];rep=[];raw=[]
    for i,(r,s,v,d) in enumerate(settings):
        D=v**4*(s**(2*d)-r**(2*d))/4
        p=.5+D/4
        power=binom.sf(cut-1,N,p)
        rows.append([r,s,v,d,fs(D),fs(p),N,cut,fs(power)])
        if i>1:continue
        seed=87001+i
        arm,out,z=draw(r,s,v,d,N,np.random.Generator(np.random.PCG64(seed)))
        hits=int((z>0).sum())
        for j in range(N):
            raw.append([seed,j+1,'YXYX' if not arm[j] else 'YXXY',*out[:,j],z[j]])
        gen=np.random.Generator(np.random.PCG64(seed+1000))
        counts=[]
        for _ in range(50):
            _,_,y=draw(r,s,v,d,N*30,gen)
            counts.extend((y.reshape(30,N)>0).sum(axis=1))
        rate=np.mean(np.array(counts)>=cut)
        hitrate=np.mean(counts)/N
        rep.append([s,seed,hits,cut,int(hits>=cut),seed+1000,len(counts),fs(hitrate),fs(rate),fs(power)])
        assert abs(hitrate-p)<6*np.sqrt(p*(1-p)/(len(counts)*N))
        assert abs(rate-power)<6*np.sqrt(power*(1-power)/len(counts))
        print('s',s,'first',hits,'repeated',len(counts),'positive',hitrate,'rejection',rate,'exact',power)
    save('first','seed history settings x0 x1 x2 x3 z',raw)
    save('power','r s v d D p_positive N threshold rejection_probability',rows)
    save('simulation','s initial_seed first_K threshold reject repeat_seed repeats positive_fraction reject_fraction exact_probability',rep)
if __name__=='__main__':run()
