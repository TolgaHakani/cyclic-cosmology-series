# boyut59b.py -- three follow-up tests of the dimension counting (d = 4, D = 10 unless stated)
# General source: string-frame density e^{-chi phi} prod R_i^{eps_i};  c^2 = c0^2 + sum_i (eps_i - chi/2)^2,
# c0 = (2d - chi(d-2))/(2 sqrt(d-2)); critical c^2 = 4(d-1)/(d-2); epsilon = c^2/2 in d = 4.
import numpy as np, sympy as sp
chi,w=sp.symbols('chi w',real=True)
print("TEST 1 -- the series' one-parameter family in (chi, w) language (heterotic frame, s = e^{-2 phi_4}, t = R^2)")
# V = exp[(4-chi) phi_4 + (w - 3 chi) sigma] = s^{-(4-chi)/2} t^{(w-3chi)/2}  ->  n = (4-chi)/2, m = (3chi - w)/2
n=(4-chi)/2; m=(3*chi-w)/2
eps=sp.simplify(n**2+m**2/3)
print("  n =",n,"  m =",m,"  epsilon(chi,w) =",sp.expand(eps))
print("  at w=0: epsilon - 3 =",sp.factor(sp.simplify(eps.subs(w,0)-3)))
g=sp.symbols('gamma')
print("  family n=3/2+gamma/3, m=3/2-gamma  <->  chi =",sp.solve(sp.Eq(n,sp.Rational(3,2)+g/3),chi)[0],", w =",sp.simplify(sp.solve(sp.Eq(m.subs(chi,1-2*g/3),sp.Rational(3,2)-g),w)[0]))
ns=4-2*sp.sqrt(3)*n/sp.sqrt(n**2+m**2/3)
ns0=sp.simplify(ns.subs(w,0)); ser=sp.series(ns0,chi,1,3).removeO()
print("  n_s(chi) at w=0 =",sp.simplify(ns0),"  expansion about chi=1:",sp.expand(ser))
for th,(nn,mm) in {28.9:(1.5168,1.4503),28.7:(1.5226,1.4438)}.items():
    c1=4-2*nn; c2=2*mm/3; e=nn**2+mm**2/3; nsv=4-2*np.sqrt(3)*nn/np.sqrt(e)
    print("  theta=%.1f: chi from n = %.4f, chi from m = %.4f, w = %.4f, eps-3 = %.5f, (1-chi)^2 = %.5f, n_s = %.4f"%(th,c1,c2,3*c1-2*mm,e-3,(1-c1)**2,nsv))
print("  other one-parameter deformations of the critical point, to first order (d ln V = x*direction):")
for name,(dn,dm) in {"coupling power (chi)":(-0.5,1.5),"volume power (w)":(0.0,-0.5),"t only":(0,1),"s only":(1,0)}.items():
    x=sp.symbols('x'); nn=sp.Rational(3,2)+x*dn; mm=sp.Rational(3,2)+x*dm
    e=sp.expand(nn**2+mm**2/3-3); nsx=sp.series(4-2*sp.sqrt(3)*nn/sp.sqrt(nn**2+mm**2/3),x,0,2).removeO()
    print("    %-22s eps-3 = %s ;  n_s-1 = %s"%(name,e,sp.simplify(nsx-1)))
print()
print("TEST 2 -- three two-tori (STU-like): moduli phi_4 and three radii; a brane wraps a subset of the tori")
for name,wr in {"D3":(0,0,0),"D5 on T2_1":(1,0,0),"D7 on T2_1xT2_2":(1,1,0),"D9":(1,1,1)}.items():
    c2full=4.5+sum(2*(e-0.5)**2 for e in wr)             # each torus = two circles
    c2stu=c2full                                           # gradient lies inside (phi_4, sigma_1..3)
    wtot=2*sum(wr); c2st=4.5+(wtot-3)**2/6.0               # single modulus t: only the overall volume
    print("  %-18s eps(four moduli s,t1,t2,t3) = %.4f   eps(two moduli s,t) = %.4f"%(name,c2stu/2,c2st/2))
print("  one-modulus case: a brane on a 2-cycle or 4-cycle has eps = 7/3 because the cycle volume is a power of t")
print()
print("TEST 3 -- heterotic and M-theory variables")
D,d=10,4
expr=sp.simplify(((2*d-chi*(d-2))**2/(4*(d-2))+w*(1-chi/2)**2+(D-d-w)*(chi/2)**2)-sp.Rational(4*(d-1),d-2))
print("  heterotic frame, c^2 - 6 =",sp.factor(expr),"  -> critical for chi = 1 (any w) or w = 2(chi-1)")
for c_,w_ in [(1,0),(2,2),(3,4),(4,6)]:
    print("    chi=%d, w=%d: c^2-6 = %s  (S-dual of the type I D%d)"%(c_,w_,expr.subs({chi:c_,w:w_}),3+w_))
al,be=sp.symbols('alpha beta',real=True)
nM=sp.Rational(4,3)-al+be/3; mM=2-be; eM=sp.expand(nM**2+mM**2/3)
print("  M-theory: tension M11^4 v^alpha L^beta -> n = 4/3 - alpha + beta/3, m = 2 - beta")
for name,(a_,b_) in {"point in CY, not stretched":(0,0),"point in CY, stretched over the interval":(0,1),"on a 2-cycle, not stretched (M5)":(sp.Rational(1,3),0),"on a 2-cycle, stretched":(sp.Rational(1,3),1),"whole CY, not stretched":(1,0),"target":(0,sp.Rational(1,2))}.items():
    print("    %-42s (n,m)=(%s,%s) eps=%s"%(name,nM.subs({al:a_,be:b_}),mM.subs(be,b_),eM.subs({al:a_,be:b_})))
print("  integer beta and alpha = (wrapped dimensions)/6 never give eps = 3; beta = 1/2 is needed: L^(1/2) = M_s/M11^(3/2)")
