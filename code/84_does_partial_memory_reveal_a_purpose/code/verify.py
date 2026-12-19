from common import *
from itertools import product
from scipy.optimize import brentq
# Exact discrete quadrature on 16 directions. The phase monomials used here
# have degree <=6, well below 16. Ties at wrap-around are reduced modulo 16.
idx=np.array(list(product(range(16),repeat=4)))
x=np.cos(idx*np.pi/8)@w
y=np.sin(idx*np.pi/8).sum(axis=1)
same=(np.diff(idx,axis=1)%8==0)
rows=[]
rb=brentq(lambda r:prob(r)-p0,0,1)
for r in [0.,rb,.5,.8,1.]:
    joint=np.prod((1-r)/16+r*same/2,axis=1)/16
    E=lambda v:np.dot(joint,v)
    cond=E(x*x*y*y)/(n*n*E(x*x))
    alt=E(x**4*y*y)/(n*n*E(x**4))
    assert abs(joint.sum()-1)<2e-13 and abs(cond-prob(r))<1.e-12 and abs(E(x*y))<1e-11
    rows.append([r,cond,prob(r),alt,alt-p0,E((x/sum(w))**4)])
save('direct16','r p16 p_polynomial p_Y_given_X4 delta_from_null p_X4',rows)
assert abs(rows[1][4])>1e-7
# Compare central results against independent algebra and verify
# that the integrated single-draw likelihood stays within density bounds.
for d in read('origin'):
    j=int(d['j'])
    if j==2: assert abs(float(d['BF_G_vs_j'])-1)<1e-12
for d in read('observer'):
    assert float(d['B21'])<=float(d['upper21'])+1e-11
    assert float(d['B23'])>=float(d['lower23'])-1e-11
# Derive actual oracle gain for independent noisy binary measurements by
# summing all outcomes without the threshold shortcut.
for b in [.5,.51,.68,.7,.72,.875,.90]:
    a=.7
    value=sum(max(.5*(a if i==h else 1-a)*(b if j==h else 1-b) for h in [0,1]) for i in [0,1] for j in [0,1])
    assert abs(value-max(a,b))<1e-14
for m in (1,2,3):
    row=next(row for row in read('backup') if int(row['ell'])==10 and int(row['m'])==m)
    t=2**(-.1);c=.30
    k=int(read('phase_run')[0]['k'])
    ell=10
    # Independent fixed quadrature over r and nested integral over U.
    from numpy.polynomial.legendre import leggauss
    nodes,h=leggauss(100)
    def q(f,l,u):
        return (u-l)/2 * np.sum(h*f(l+(1+nodes)*(u-l)/2))
    def pdf(r):return 2*r*binom.pmf(k,N,prob(r))
    norm=q(pdf,c,1.)
    computed=q(lambda r:pdf(r)*np.array([q(lambda u:m*u**(m-1)*(.4*(v*u)**ell-.2),t/v,1.) for v in r]),t,1.)/norm
    assert abs(computed-float(row['oracle_gain']))<1e-11
print('All cross-checks passed.')
