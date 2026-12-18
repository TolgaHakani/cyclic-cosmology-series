"""Paper 74. Independent arithmetic checks in natural units, Python 3.9+.
No external data access. Values of w are samples, not fitted parameters."""
from math import sqrt, pi, sinh, cosh, tanh, atanh, exp, log, isclose
def same(x,y):
    assert isclose(x,y,rel_tol=2e-9,abs_tol=2e-12), (x,y)
for w in (.347,.212,.445):
    X=atanh(w)
    A,B=cosh(X),sinh(X)
    same(B/A,w)
    am=1/(3*w*w)
    ap=w*w/3
    # Finite-difference d ln(A_i) / d(chi/M).
    dx=1e-6
    for f,a in ((cosh,ap),(sinh,am)):
        dlog=(log(f(X+dx))-log(f(X-dx)))/(2*dx*sqrt(6))
        same(2*dlog*dlog,a)
    phi=w**(-2)-1
    omega=-3*phi/(2*(1+phi))
    same(am,1/(2*omega+3))
    same((1-am)/(1+am),(2-phi)/(4+phi))
    same(am*ap,1/9)
    print('w, alpha-, alpha+, gamma- (massless):',w,am,ap,(1-am)/(1+am))
# Visible units. H(T) assumes one radiation bath and standard 4D expansion.
Mred=2.435e18 # GeV
g=106.75
def H(T):return sqrt(pi*pi*g/90)*T*T/Mred*1e9 # eV
for length in [50,38.6]:
    mass_eV=.1973269804/length
    for xi in [1,10,100]:
        T=sqrt(mass_eV/(xi*H(1.)))
        same(xi*H(T),mass_eV)
        print('range um, mass meV, xi, T GeV:',length,1000*mass_eV,xi,T)
print('H(1700 GeV) in meV:',1000*H(1700))
# Two vacuum branes, ell=1. Equality of the clock ratios is tested in two slicings.
yp,ym=atanh(.2),atanh(.4)
D=log(tanh(ym/2)/tanh(yp/2))
r=sinh(yp)/sinh(ym)
same(r,exp(-D)*(1-tanh(ym/2)**2)/(1-tanh(yp/2)**2))
same(r,.2/.4*sqrt((1-.4**2)/(1-.2**2)))
for y in (yp,ym):
    same(sinh(y)**2,cosh(y)**2-1)
    print('H ell, |sigma|/critical, elapsed in ell per decade:',sinh(y),cosh(y),log(10)/sinh(y))
print('D/ell, tau-/tau+, exp(-D/ell):',D,r,exp(-D))
# Re-express extra negative tension as a constant negative energy density.
x=1-cosh(ym)
same(x*(x-2),sinh(ym)**2)
print('rho_extra / sigma_c:',x)
for x in (.01,.5,1,1.99):
    assert x*(x-2)<0
# Exact expanding EFT vacuum: positive scalar mass, H constant.
for mu in (.001,1,2,1e3):
    root=complex(9-4*mu*mu)**.5
    assert max(((-3+root)/2).real,((-3-root)/2).real)<0
# Traceless radiation and a positive vacuum energy, dimensionless test units.
M, V0, D = 1.3, .9, 2.1
H0=sqrt(V0/(3*M**2))
for t in (1e-5,.1,1,10,50):
    a2=sqrt(D/V0)*sinh(2*H0*t)
    Hrad=H0/tanh(2*H0*t)
    same(3*M*M*Hrad**2,V0+D/a2**2)
    same(-2*H0**2/sinh(2*H0*t)**2,-2*D/(3*M*M*a2**2))
print('Radiation + vacuum: Friedmann and time derivative checked at 5 times.')
print('Checks passed.')
