"""Post-pilot checks for draft 2. No new data or primary decisions.
One transition. All bands are defined by the SAME baseline score h^2,
including in the two-rate mixture. The controls are not stratified."""
from common import read, save
import numpy as np
from scipy.special import roots_legendre
from scipy.optimize import brentq
from scipy.stats import binom
from scipy.integrate import quad

mix = read('mix3')[0]
rho = float(mix['weight_low'])
rate = float(mix['rate_high'])
c = .3
primary = read('design3')[0]
assert int(primary['theta']) == 2 and int(primary['ell']) == 1
m, k = int(primary['pairs']), int(primary['cutoff'])

def distribution(theta, low, high, order):
    """Return mass and UNNORMALIZED rank scores in low <= h^2 < high.
    Integrate over R^theta and U=S/R, with U cut at both score edges."""
    x, w = roots_legendre(order)
    x, w = (x + 1) / 2, w / 2
    r = (c**theta + (1 - c**theta) * x[:, None])**(1/theta)
    def edge(level):
        h = np.sqrt(level)
        return 2 / (1+h + np.sqrt((1+h)**2 - 2.56*r*r*h))
    lo, hi = edge(high), edge(low)
    u = lo + (hi - lo) * x
    weight = w[:,None] * w * (hi - lo) * theta * u**(theta - 1)
    score = ((1-u) / (u * (1 - .64*r*r*u)))**2
    assert np.all((score > low) & (score < high))
    # Rank formulas for D and J are only used at rate 2.
    return np.array([weight.sum(), (weight*(.5 + score*(1-score)/2)).sum(),
                     (weight*(.5 + (1-score**3)/6)).sum()])

def band(a,b):
    def evaluate(n):
        mass, d, j = distribution(2,a,b,n)
        lo = rho * distribution(1,a,b,n)[0]
        hi = (1-rho) * distribution(rate,a,b,n)[0]
        wc = float(mix['weight_low_C'])
        we = lo / (lo + hi)
        qm = .5 + (wc-we) * (rate/(rate+1)-.5)
        return np.array([a,b,mass,lo+hi,d/mass,j/mass,qm])
    row = evaluate(128)
    assert np.max(abs(row-evaluate(80))) < 2e-12
    return row

rows = [band(i/4,(i+1)/4) for i in range(4)] + [band(0.,1.)]
data = np.asarray(rows)
whole = data[-1]
for col in (4,5,6):
    weights = data[:-1,3 if col==6 else 2]
    assert abs(np.average(data[:-1,col], weights=weights) - whole[col]) < 5e-13
assert abs(whole[2]-float(primary['eligible'])) < 1e-12
assert abs(whole[4]-float(primary['win_D'])) < 1e-12
assert abs(whole[4]-whole[6]) < 1e-12
assert abs(whole[2]-whole[3]) < 1e-12
save('profile3','A_low A_high mass_fixed mass_mix q_D q_J q_mix',rows)
save('rejection3','model q pairs cutoff rejection',
     [[name,q,m,k,binom.sf(k-1,m,q)] for name,q in zip(('P','M','D','J','mix'),(.5,.5,*whole[4:]))])

# Solve for a positive local maximum of F_mix(u) - u^2, without rounding u.
def first_counts(criterion,u):
    p0, p1 = u*u, rho*u+(1-rho)*u**rate
    n = np.arange(1,2001)
    cut = binom.isf(.05,n,p0).astype(int)+1
    power = binom.sf(cut-1,n,p1)
    i = np.flatnonzero(power >= .8)[0]
    critical = int(cut[i])
    size = binom.sf(critical-1,n[i],p0)
    assert size<=.05 < binom.sf(critical-2,n[i],p0)
    return [criterion,u,p0,p1,n[i],critical,size,power[i]]
u_star = brentq(lambda u:rho+(1-rho)*rate*u**(rate-1)-2*u,0.,.5,xtol=1e-14)
assert (1-rho)*rate*(rate-1)*u_star**(rate-2) < 2
tests = [first_counts('stationary',u_star),first_counts('rounded',.211)]
save('first_two','cut_rule u F_fixed F_mix first_n k_min size power',tests)

# Cross-check rank identities by integrating the change in rank from V1.
# For J the new rank y must exceed both x and A. For D only x<=A<y matters.
for A in (0.,.05,.25,.5,.8,1.):
    d = quad(lambda y:quad(lambda x:y-x,0,A)[0],A,1)[0]
    j = quad(lambda y:quad(lambda x:y-x,0,y)[0],A,1)[0]
    assert abs(d - A*(1-A)/2)<1e-14
    assert abs(j - (1-A**3)/6)<1e-14
# Direct gain test vs. the limiting switch, and the equivalent log-odds surface.
for r in (.4,.7,.98):
    for u in (.24,.52,.75,.85,.97):
        s=r*u
        h=(1-u)/(u*(1-.64*r*s))
        a,b=.5+.4*r,.5+.4*s
        V=np.linspace(.0005,.9995,101)
        d=.5+.4*s*V
        gain=np.maximum(0,(1-a)*b*d-a*(1-b)*(1-d))
        logit=lambda p:np.log(p/(1-p))
        assert np.array_equal(logit(b)+logit(d)>logit(a),V>h)
        assert np.array_equal(gain[:,None]>gain[None,:],V[:,None]>np.maximum(h,V[None,:]))
print('Alternative rules and the two-mode diagnostic checked.')
