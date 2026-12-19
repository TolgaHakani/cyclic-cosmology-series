from common import *
from scipy.special import gammaln
from numpy.polynomial.legendre import leggauss
from scipy.optimize import brentq
K=int(read('phase_run')[0]['k'])
def like(r,k=K):
    p=prob(r)
    return math.exp(gammaln(N+1)-gammaln(k+1)-gammaln(N-k+1)+k*math.log(p)+(N-k)*math.log1p(-p))
def den(r,c,j):return j*r**(j-1)/(1-c**j)
def z(c,j,k=K):
    return integ(lambda r:den(r,c,j)*like(r,k),c,1.)
# One r per universe. Full mass function via separate Gauss-Legendre quadrature.
def distributions(c,nodes):
    x,h=leggauss(nodes); r=(x+1)*(1-c)/2+c; h=h*(1-c)/2
    P=binom.pmf(np.arange(N+1)[None,:],N,prob(r)[:,None])
    J=np.stack([h*den(r,c,j) for j in (1,2,3)])
    return J@P
c=.30
m1,m2,m3=[z(c,j) for j in (1,2,3)]
F=distributions(c,120); check=distributions(c,220)
assert np.max(abs(F-check))<5e-12 and np.max(abs(F.sum(axis=1)-1))<2e-10
assert max(abs(F[:,K]-[m1,m2,m3]))<1e-12
rows=[]
for j in [1,2,3]:
    tv=sum(abs(F[1]-F[j-1]))/2
    rows.append([j,F[j-1,K],F[1,K]/F[j-1,K],tv,(1+tv)/2,sum(F[j-1,665:])])
save('origin','j probability_K BF_G_vs_j TV_distance best_equal_prior_accuracy p_high_665',rows)
rows=[]
for a in [0,.10,.30,.50,.70,.80,.90,.95]:
    vals=[z(a,j) for j in (1,2,3)]
    rows.append([a,*vals,vals[1]/vals[0],vals[1]/vals[2],2/(1+a),2*(1-a**3)/(3*(1-a**2))])
save('observer','floor Z1 Z2 Z3 B21 B23 upper21 lower23',rows)
# Controlled sensitivity to the count at fixed sample size.
rows=[]
for k in [536,600,625,634,665,690,711,718,750,790,825]:
    m=[z(c,j,k) for j in (1,2,3)]
    rows.append([k,math.exp(binom.logpmf(k,N,prob(r0))-binom.logpmf(k,N,p0)),m[1]/m[0],1.,m[1]/m[2]])
save('counts','k LR_fixed08_vs_independent BF21 BF22 BF23',rows)
# Mixture alpha is the conditional weight on model G within C. Alternative goals
# O are assigned explicitly varied illustrative predictive ratios, not estimated.
a=m2/m1;b=m2/m3
rows=[]
for target,B in [('N1',a),('N2',1.),('N3',b)]:
    for other in [.5,.8,1.,1.25]:
        for mix in [0.,.25,.5,.75,1.]:
            rows.append([target,B,other,mix,mix*B+(1-mix)*other,(1-other)/(B-other) if B!=other else ''])
save('mixture','base BF_goal BF_other lambda BF_C crossing_if_in_unit_interval',rows)
# Physical competitor alpha*N1 + (1-alpha)*N3.
print('Z1 Z2 Z3',m1,m2,m3,'mix N1 critical',(m3-m2)/(m3-m1),'lambda threshold O=.8',.2/(a-.8))
# Surviving alternate channel S=r U; m indexes CDF(U)=u^m. A second
# physically distinct causal story can produce the very same U distribution.
rows=[]
for ell in (1,4,10,25):
    t=2**(-1/ell)
    posterior=lambda f,l=c: integ(lambda r:like(r)*den(r,c,2)*f(r),l,1.)/m2
    pr=posterior(lambda r:1.,max(c,t))
    er=posterior(lambda r:r**ell)
    for m in [1,2,3]:
        # P(s^ell >= 1/2), the ideal threshold for a gain over a=.7.
        flag=posterior(lambda r:1-(t/r)**m,max(c,t))
        # Expected accuracy gain if an observer knows both reliabilities.
        gain=posterior(lambda r: .4*r**ell*m/(m+ell)*(1-(t/r)**(m+ell))-.2*(1-(t/r)**m),max(c,t))
        true=.5+.4*er*m/(m+ell)
        agree=.5+.16*er*m/(m+ell)
        rows.append([ell,m,t,pr,flag,flag/pr,true,agree,gain])
save('backup','ell m t primary_flag backup_flag conditional_on_primary calibrated_accuracy noisy_agreement oracle_gain',rows)
# Earlier ideal threshold calculation, before any K, conditioned only on r>=c.
t=2**(-.1)
save('baseline','j threshold P_primary_before_counts',[[j,t,(1-t**j)/(1-c**j)] for j in [1,2,3]])
# Exact identity of the full data likelihood under the two-mode natural
# competitor. Draw independent uniform pairs and integrate over the triangle.
check=integ(lambda r:integ(lambda s:2*like(r)/(1-c*c),0,r),c,1)
assert abs(check-m2)<1.e-12
