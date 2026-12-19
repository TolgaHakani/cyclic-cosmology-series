from common import *
# Conditional test predefines s (or observes the runner-up first), then
# uses an unused observation of R. Do not multiply by the marginal count BF.
c=.30;alpha=.05;K=int(read('phase_run')[0]['k'])
def L(r):return binom.pmf(K,N,prob(r))
def p_gamma(a,b,gamma):
    if gamma==0:return math.log(b/a)/math.log(1/a)
    return ((b/a)**gamma-1)/((1/a)**gamma-1)
rows=[]
for a in (.3,.5,.8,.9,2**(-.1),.95,.99):
    log=math.log(1/a)
    b=a+alpha*(1-a)
    gm=p_gamma(a,b,0)
    hi=(1-a)/(a*log)
    lo=(1-a)/log
    # A hypothetical S stratum. This is a sensitivity calculation, not a new data set.
    num=integ(lambda r:L(r)/(r*log),a,1)
    den=integ(lambda r:L(r)/(1-a),a,1)
    assert lo<=num/den<=hi
    # Alternative detection point biased J mixture: unnormalised joint density
    # at fixed s is constant as a function of r. Test several s, including s<c.
    for s in [a, a/2 if a==c else a]:
        for j in [2,3,6,11]:
            weight=j*(j-1)*s**(j-2)/(1-c**j)
            assert abs(integ(lambda r:weight,a,b)/integ(lambda r:weight,a,1)-alpha)<1.e-12
    rows.append([a,b,alpha,gm,gm/alpha,lo,hi,num/den,p_gamma(a,b,.5),p_gamma(a,b,2)])
save('order_test','a close_threshold null_prob goal_prob close_BF lower_BF upper_BF illustrative_BF_given_s_K alt_gamma_half alt_gamma_two',rows)
# Direct independent validation. G is sampled hierarchically. Null modes have
# iid uniform retentions. We test the conditional percentile over varying s.
rng=np.random.default_rng(8405)
rows=[]
for j in [2,3,5,10,0]:
    acc=count=0;expect=0.;var=0.
    for _ in range(25):
        if j:
            z=np.sort(rng.random((20000,j)),axis=1)
            r=z[:,-1];s=z[:,-2]
        else:
            r=rng.random(20000)**.5
            s=r*rng.random(20000)**.5
        take=r>=c; r=r[take];s=s[take]
        a=np.maximum(s,c)
        pr=np.full_like(a,alpha) if j else np.log1p(alpha*(1-a)/a)/(-np.log(a))
        acc+=len(a);count+=int(np.sum(r<=a+alpha*(1-a)))
        expect+=sum(pr);var+=sum(pr*(1-pr))
    z=(count-expect)/math.sqrt(var)
    assert abs(z)<6
    rows.append(['N'+str(j) if j else 'G_backup',acc,count,count/acc,expect/acc,z])
save('order_simulation','model accepted close fraction predicted standardized_error',rows)
