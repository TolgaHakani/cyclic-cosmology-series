from common import *
from scipy.optimize import brentq

# Two-component Fourier expansion, independent of the paired-index derivation.
# E[X^a Y^b exp(i k theta)] is retained on a+b+abs(k)<=4.
def four(w,r):
    F={(0,0,0):1.}
    for v in w:
        G={}
        for a in range(3):
            for b in range(3):
                for k in range(-4+a+b,5-a-b):
                    z=0j
                    for x in range(a+1):
                        for y in range(b+1):
                            c=math.comb(a,x)*math.comb(b,y)*(v/2)**x*(1/(2j))**y
                            for h in range(x+1):
                                for g in range(y+1):
                                    u=k+2*(g+h)-x-y
                                    fac=1 if u==0 else (r if u%2==0 else 0)
                                    z+=c*math.comb(x,h)*math.comb(y,g)*(-1)**(y-g)*fac*F.get((a-x,b-y,u),0.)
                    G[a,b,k]=z
        F=G
    m=F[2,2,0]/(F[2,0,0]*F[0,2,0])
    assert abs(F[1,1,0])<1.e-10 and abs(m.imag)<1.e-12
    return m.real
rows=[]
for n1 in [1,2,4,7,13,25,49]:
    v=weights(n1)
    c=coefficients(n1)
    f=lambda r: np.polynomial.polynomial.polyval(r,c)*2*n1
    blind=brentq(lambda r:f(r)-1,0,1) if f(1)>=1 else ''
    for t in [0,.2,.5,.8,.95,1.]:
        m=f(t);b=four(v,t)
        assert abs(m-b)<2e-11
        rows.append([n1,t,m,b,m/(2*n1),blind])
save('moments','n r M M_fourier p2_given1 blind_r',rows)
save('kernel','power coefficient',list(enumerate(poly)))
cut=int(binom.isf(.05,N,p0))+1
assert binom.sf(cut-1,N,p0)<=.05<binom.sf(cut-2,N,p0)
two=int(binom.ppf(.025,N,p0))-1,int(binom.isf(.025,N,p0))+1
assert binom.cdf(two[0],N,p0)<=.025 and binom.sf(two[1]-1,N,p0)<=.025
blind=brentq(lambda r:prob(r)-p0,0,1)
rows=[]
for name,t,p in [('independent','',p0),('reset',0,prob(0)),('blind',blind,p0),('target',r0,prob(r0)),('retention',1,prob(1))]:
    rows.append([name,t,p,N,p*N,cut,binom.sf(cut-1,N,p),*two,binom.cdf(two[0],N,p)+binom.sf(two[1]-1,N,p)])
save('power','source r p N mean high_cut high_prob lower upper two_tail_prob',rows)

# All simulations use the first N accepted histories in each independent stream.
# The reference experiment is always stream 0. No seed search.
def phase(r,rng,size):
    a=np.empty((n,size))
    a[0]=rng.uniform(0,2*np.pi,size)
    for j in range(1,n):
        a[j]=np.where(rng.random(size)<r,a[j-1]+np.pi*rng.integers(2,size=size),rng.uniform(0,2*np.pi,size))
    return a
def simulate(rng,r,indep):
    total=hit=k=0
    while hit<N:
        B=8192
        a=phase(r,rng,B)
        X=w@np.cos(a)
        Y=np.sin(phase(r,rng,B) if indep else a).sum(axis=0)
        gate1=rng.random(B)<(X/sum(abs(w)))**2
        gate2=rng.random(B)<(Y/n)**2
        pos=np.flatnonzero(gate1)
        take=min(len(pos),N-hit)
        k+=int(gate2[pos[:take]].sum())
        hit+=take
        total+=int(pos[take-1])+1 if hit==N else B
    return total,k
rows=[]
for j,(name,t,independent) in enumerate([('target',r0,False),('independent',r0,True),('blind',blind,False),('reset',0.,False)]):
    q=p0 if independent else prob(t)
    seed=8401+j
    total,k=simulate(np.random.default_rng(seed),t,independent)
    rows.append([name,seed,total,N,k,k/N,q,(k-N*q)/math.sqrt(N*q*(1-q)),binom.sf(k-1,N,p0),math.exp(binom.logpmf(k,N,prob(r0))-binom.logpmf(k,N,p0))])
save('phase_run','source seed generated selected k fraction p z p_high_null LR_fixed08_vs_independent',rows)
print('w',w,'coeff',poly,'gate1',sum(w*w)/(2*sum(w)**2))
