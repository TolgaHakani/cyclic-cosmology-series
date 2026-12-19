"""Main experiment defined in PROTOKOL.md and exploratory design grid."""
from third_model import *
grid=[]
for theta in (2,1,3,4):
    for ell in (1,4,10,25):
        z=integral(ell,theta)
        error=max(abs(np.array(z)-integral(ell,theta,m=160)))
        assert error<5e-11,(ell,theta,error)
        grid.append([theta,ell,*z,*power_design(z[-1])])
save('design3','theta ell eligible useful_P useful_D_and_M gain_P gain_D gain_M win_D pairs cutoff size power',grid)
q=grid[0][8]
m,k,alpha,power=power_design(q)
print('Design:',q,m,k,alpha,power)
runs=[]
pairs=[]
for j,(label,seed) in enumerate([('P',84101),('D',84102),('M',84103)]):
    rng=np.random.Generator(np.random.PCG64(seed))
    blocks=[]
    while True:
        blocks.append(rng.random((4,8192)))
        raw=np.hstack(blocks)
        r=np.sqrt(.09+.91*raw[0])
        s=r*np.sqrt(raw[1])
        b=threshold(r,s,1)
        e=np.flatnonzero(b<1)[:m]
        control=np.flatnonzero(b>=1)[:m]
        if min(len(e),len(control))==m:break
    v1,v2=np.sqrt(raw[2:])
    v=(v1,np.where((v1<=b)&(b<v2),v2,v1),np.maximum(v1,v2))[j]
    assert not np.any(v[e]==v[control])
    hit=v[e]>v[control]
    K=int(hit.sum())
    pv=binom.sf(K-1,m,.5)
    runs.append([label,seed,1+max(e[-1],control[-1]),m,K,K/m,pv,int(K>=k)])
    pairs.extend([label,i+1,ei+1,ci+1,int(z)] for i,(ei,ci,z) in enumerate(zip(e,control,hit)))
print('Main trials:',runs)
save('trials3','model seed screened pairs wins rate tail reject',runs)
save('pairs3','model pair idx_E idx_C win_E',pairs)
# Corrections to the initial phase experiment, unrelated to the rank test.
ref=binom.pmf(718,N,p0)
rows=[[float(u['floor']),float(u['Z1'])/ref,float(u['Z2'])/ref] for u in read('observer')]
save('phase_lr','c LR_uniform LR_linear',rows)
kk=int(binom.ppf(.05,N,p0))-1
assert binom.cdf(kk,N,p0)<=.05<binom.cdf(kk+1,N,p0)
save('phase_lower','max_K size power_reset',[[kk,binom.cdf(kk,N,p0),binom.cdf(kk,N,prob(0))]])
