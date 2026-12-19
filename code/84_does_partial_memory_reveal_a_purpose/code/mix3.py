"""Exploratory counterexample. Tune a two-rate null to two summary statistics."""
from third_model import *
from scipy.optimize import brentq
e,*_,q=integral()
a=integral(theta=1)[0]
def mix(t):
    # p = proportion at rate 1 among systems already passing R>=c.
    b=integral(theta=t,m=128)[0]
    p=(b-e)/(b-a)
    we=p*a/e
    wc=p*(1-a)/(1-e)
    win=.5+(wc-we)*(t/(1+t)-.5)
    return p,we,wc,win,p*a+(1-p)*b,wc/2+(1-wc)*2**(-t)
t=brentq(lambda t:mix(t)[3]-q,2.,4.,xtol=1e-13)
p,we,wc,win,pe,pc=mix(t)
assert abs(pe-e)<1e-12 and abs(win-q)<1e-12 and 0<p<1
# First exact-binomial design at the stated alternative for a NEW sample of controls.
v=np.arange(1,2001)
crit=binom.isf(.05,v,.25).astype(int)+1
power=binom.sf(crit-1,v,pc)
z=np.flatnonzero(power>=.8)[0]
m,k=v[z],crit[z]
assert binom.sf(k-1,m,.25)<=.05<binom.sf(k-2,m,.25)
save('mix3','rate_low rate_high weight_low weight_low_E weight_low_C q eligible C_cdf_half new_m new_k size power',
    [[1,t,p,we,wc,win,pe,pc,m,k,binom.sf(k-1,m,.25),power[z]]])
