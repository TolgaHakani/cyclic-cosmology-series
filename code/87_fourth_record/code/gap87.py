"""Exploratory follow-up to H87-04. Direct trajectories; no inferred parameters."""
import numpy as np
from scipy.stats import binom
from check87 import save,fs
r,s,d=.72,.9,3
q=r/s
gaps=[1,4,8,16,32]
D0=(s**(2*d)-r**(2*d))/4
N=16384
threshold=int(binom.isf(.05,N,.5)+1)
assert binom.sf(threshold-1,N,.5)<=.05<binom.sf(threshold-2,N,.5)
def freq(rng,n):
    return 2*np.arctan((1-q)/(1+q)*np.tan(rng.uniform(-np.pi/2,np.pi/2,n)))
def paths(rng,n,a,flip):
    # Only phase resets allow a frequency redraw. Simulate one step at a time.
    phi=rng.uniform(-np.pi,np.pi,n)
    omega=freq(rng,n)
    store={0:phi.copy()}
    times={d}|{j+g for g in gaps for j in [d,2*d]}
    for j in range(1,max(times)+1):
        reset=rng.random(n)>=s
        phi+=omega
        phi[reset]=rng.uniform(-np.pi,np.pi,reset.sum())
        redraw=reset&(rng.random(n)<(a/2 if flip else a))
        if flip:omega[redraw]*=-1
        else:omega[redraw]=freq(rng,redraw.sum())
        if j in times:store[j]=phi.copy()
    return store
def run():
    outputs=[];power=[]
    for i,a in enumerate([0,.25,.5,1,1]):
        flip=i==4
        mode="flip" if flip else ("hold" if a==0 else "redraw")
        seed=87100+i
        rng=np.random.Generator(np.random.PCG64(seed))
        lam=1-(1-s)*a
        buff={g:[] for g in gaps}
        for _ in range(8):
            n=50000
            t=paths(rng,n,a,flip)
            L=t[d]-t[0]
            for g in gaps:
                M=t[2*d+g]-t[d+g]
                u,w,x,y=t[0],t[d],t[d+g],t[2*d+g]
                # Two estimators of D. First, integrate only signs. Second, average over common phase too.
                raw=np.sin(u)*np.cos(w)*np.sin(x-y)
                rot=.5*np.sin(L)*np.sin(M)
                B=.5*np.cos(L)*np.cos(M)
                buff[g].append(np.array([raw,rot,B,np.cos(y-u)/2]))
        for g in gaps:
            vals=np.hstack(buff[g]);n=vals.shape[1]
            means=vals.mean(axis=1);se=vals.std(axis=1,ddof=1)/np.sqrt(n)
            Dg=D0*lam**g
            refs=np.array([Dg,Dg,(D0 if flip else Dg)+r**(2*d)/2,r**(2*d+g)/2])
            z=abs(means-refs)/se
            assert z.max()<6
            outputs.append([mode]+[fs(x) for x in (a,lam,g,seed,n,Dg,means[0],se[0],means[1],se[1],refs[2],means[2],se[2],refs[3],means[3],se[3],z.max())])
        # New independent histories in a projected randomized gap experiment.
        # Z is the signed setting product. W=Z for g=1 and -Z for g=32.
        delta=D0*(lam-lam**32)
        pos=.5+delta/8
        p=binom.sf(threshold-1,N,pos)
        power.append([mode,'D']+[fs(x) for x in (a,lam,D0*lam,D0*lam**32,delta,pos,N,threshold,p)])
        # B uses XXXX and YYXX, both with positive weight.
        B1=(D0 if flip else D0*lam)+r**(2*d)/2
        B32=(D0 if flip else D0*lam**32)+r**(2*d)/2
        pB=.5+(B1-B32)/8
        power.append([mode,'B']+[fs(x) for x in (a,lam,B1,B32,B1-B32,pB,N,threshold,binom.sf(threshold-1,N,pB))])
    save('gaps','mode a lambda g seed n D D_raw se_raw D_rot se_rot B B_rot se_B A_end A_rot se_A max_abs_z',outputs)
    save('gap_power','mode statistic a lambda value1 value32 difference p_positive N threshold reject_probability',power)
    print('25 middle-gap checks, 400000 histories per model. Max abs standardized residual:',max(float(row[-1]) for row in outputs))
if __name__=='__main__':run()
