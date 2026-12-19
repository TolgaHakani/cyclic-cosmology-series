from common import *
from scipy.stats import binom
# R is the largest mode, S the second. Given S=s, cutoff R>=c,
# compare a fixed-rate log Poisson process with the stronger backup law.
c=.30; alpha=.05; t=2**(-.1)
rows=[]
for a in [.3,.5,.8,.9,t,.95]:
    b=a**(1-alpha)
    p=(1-a**alpha)/(1-a)
    cap=-math.log(a)/(1-a)
    assert abs(p-integ(lambda r:a/((1-a)*r*r),a,b))<1e-11
    assert p/alpha<=cap and abs(math.log(b/a)/(-math.log(a))-alpha)<1e-12
    # Independent pairs at identical conditional s, single upper-tail binomial test.
    # Smallest sample size giving power >= .8 for this particular discrete test.
    limit=1
    while binom.sf(binom.isf(.05,limit,alpha),limit,p)<.80:limit*=2
    ar=np.arange(1,limit+1)
    crit=binom.isf(.05,ar,alpha)+1
    powers=binom.sf(crit-1,ar,p)
    h=int(np.flatnonzero(powers>=.8)[0])
    rows.append([a,b,p,p/alpha,cap,h+1,int(crit[h]),powers[h],binom.sf(crit[h]-1,h+1,alpha)])
save('bonus','a cutoff goal_rate flag_BF bound first_N k_min power size',rows)
# Numerically check all joint laws on the same events; no creator prior.
rng=np.random.default_rng(8406)
rows=[]
for name in ('PP_1','PP_2','PP_4','G2','G3','N_max23'):
    accepted=passed=0; tot=np.zeros(4);expn=var=0.
    for _ in range(20):
        if name.startswith('PP'):
            rate=int(name[-1])
            x,y=rng.exponential(1/rate,(2,25000))
            r=np.exp(-x);s=np.exp(-x-y);bonus=False
        else:
            r=rng.random(25000)**.5
            if name=='N_max23':
                # Latent, ordered envelope: first keep the more persistent
                # of two iid modes, then the max of three independent fractions.
                r=rng.random((2,25000)).max(axis=0)
                s=r*rng.random((3,25000)).max(axis=0)
            else:s=r*rng.random(25000)**(1/int(name[-1]))
            bonus=name!='G2'
        i=r>=c;r=r[i];s=s[i];a=np.maximum(s,c)
        ph=(1-a**alpha)/(1-a) if bonus else np.full_like(r,alpha)
        q=r<=a**(1-alpha)
        accepted+=len(r);passed+=int(sum(q))
        expn+=np.sum(ph);var+=np.sum(ph*(1-ph))
        tot+=np.array([r.sum(),s.sum(),np.sum(s/r),np.sum(s>=t)])
    z=(passed-expn)/math.sqrt(var)
    assert abs(z)<6
    rows.append([name,accepted,*(tot/accepted),passed/accepted,expn/accepted,z])
save('bonus_run','mechanism accepted Rmean Smean Umean S_long fraction predicted z',rows)
# Missing mass when very weak modes below epsilon are excluded.
save('cutoff','epsilon P_missing_given_Rgec',[[e,2*e*e*math.log(1/c)/(1-c*c)] for e in [1e-1,1e-2,1e-3]])
