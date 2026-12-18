"""H77 Appendix A. Check a conditional identity in Cline & Vinet conventions.
Uses the printed intermediate equations, not a full second-order bulk solution.
No free modes, radiation only on y=1 in the first test, stiff potentials, one common slicing.
"""
from math import exp, log, isclose
from scipy.integrate import solve_ivp, quad
import sympy as S

# Time conversion and simplification of [5], (A.1).
s,q,p,B,h=S.symbols('s q p B h', real=True)
# q=s_y, p=A0_y, B=b0^2 exp(2 A0), h=H_leading^2
assert S.series(S.exp(3*s)*(1-4*s),s,0,2).removeO()==1-s
psi=-q
dpsi=-4*p*q-B*h
source=2*3*s*dpsi+2*psi**2-8*p*3*s*psi+8*B*h*s
assert S.expand(source-2*(q**2+s*B*h))==0
print('Time conversion and reduced source: passed')

def audit(w,bend):
    # Work in units b0=1; s below divided by h, Fpsi by h^2.
    # bend=0 is the weak-backreaction coefficient limit.
    # Nonzero bend is a mathematical profile check only.
    ell=-log(w)
    def ode(y,v):
        sy,j,acc=v
        A=ell*y+bend*y*(y-1)
        Ap=ell+bend*(2*y-1)
        grad=exp(4*A)*j
        ps=-grad
        dps=4*Ap*ps-exp(2*A)
        F=6*sy*dps+2*ps**2-24*Ap*sy*ps+8*sy*exp(2*A)
        return grad,exp(-2*A),exp(-4*A)*F
    sol=solve_ivp(ode,(0,1),(0.,0.,0.),method='DOP853',rtol=3e-13,atol=1e-15)
    assert sol.success
    s1,j1,integral=sol.y[:,-1]
    assert isclose(integral/j1,2*s1,rel_tol=1e-10)
    if bend==0:
        # h=8*pi*G*rhobar/3. Divide Delta by h^2/(4*K^2).
        scaled=4*ell**2*integral/j1
        expect=(w**-2-1)**2
        assert isclose(scaled,expect,rel_tol=1e-10)
        # Integral of the profile computed in a separate variable.
        check=quad(lambda x:x**3*(1-x**-2)/2,1,1/w)[0]
        assert isclose(check/ell**2,s1,rel_tol=1e-10)
        print(f'w={w:g} from (3.13)={scaled:.10g} endpoint={expect:.10g} printed (4.12)={w**-6:.10g} ratio={scaled*w**6:.10g}')
for w in (.5,.2,.1,.01,.001):
    for bend in (0,.2):
        audit(w,bend)
print('Single-source checks passed.')

# Two separately conserved radiation fluids. g=8*pi*G/3, K=AdS curvature.
# Bbar = w**4 * rho_minus; Pstar = rho_plus. Use x = exp(K*proper_distance).
W,X,Dm,Dp=S.symbols('w x Bbar Pstar', positive=True)
# Integrate -Psi from Cline-Firouzjahi (21)-(26), with F=x^-2.
# Units for the endpoint response are 8*K**2/g.
integrand=4*((Dm+W**2*Dp)*X**3-(Dm+Dp)*X)
scaled_s=S.factor(S.integrate(integrand,(X,1,1/W)))
derived=S.factor(scaled_s*(Dm+Dp))
assert S.simplify(derived-(1-W**2)**2*(Dm+Dp)*(Dm-W**2*Dp)/W**4)==0

def diff_from_print(power):
    # [5] (4.12) minus (4.11), divided by g**2/(4*K**2).
    plus=-(W**2*Dp-Dm)*Dm/W**power
    minus=(W**2*Dp-Dm)*Dp/W**4
    return S.expand(plus-minus)
printed=diff_from_print(6)
trial=diff_from_print(4)
assert S.simplify(derived-(1-W**2)**2*trial)==0
monomials=[Dm**2,Dm*Dp,Dp**2]
def coeffs(poly):
    P=S.Poly(poly,Dm,Dp)
    return [S.factor(P.coeff_monomial(m)) for m in monomials]
a,b,c=map(coeffs,[derived,printed,trial])
assert b[1]==0 and a[1]!=0
assert [S.limit(v/u,W,0,dir='+') for u,v in zip(a,b)]==[S.oo,0,1]
assert all(S.limit(u/v,W,0,dir='+')==1 for u,v in zip(a,c))
print('Terms | first order | printed | test replacement')
for row in zip(monomials,a,b,c):
    print(' | '.join(map(str,row)))

# Independent numerical check. Solve the first-order geometry as an IVP,
# starting at the positive brane. Set K=g=1 and use unit basis sources
# to extract perturbative coefficients, not finite-density predictions.
def delta(w,Bbar,Pstar):
    tmax=-log(w)
    def eq(t,v):
        return v[1],4*v[1]+(Bbar+Pstar)*exp(2*t)
    sol=solve_ivp(eq,(0,tmax),(0,-(1-w*w)*Pstar/2),rtol=5e-14,atol=2e-16,method='DOP853')
    assert sol.success
    end,grad=sol.y[:,-1]
    assert abs(grad*w**4-(1-w*w)*Bbar/2)<2.e-11
    return 8*(Bbar+Pstar)*end
for w in (.8,.5,.2,.1,.05,.01):
    aa=delta(w,1,0)
    bb=delta(w,0,1)
    observed=[aa,delta(w,1,1)-aa-bb,bb]
    expected=[float(f.subs(W,w)) for f in a]
    err=max(abs(x/y-1) for x,y in zip(observed,expected))
    assert err<1.e-8
    print(f'w={w:g} mixed={observed[1]:.10g} max relative deviation={err:.3g}')
print('All checks passed. Only leading powers agree under the test replacement.')
