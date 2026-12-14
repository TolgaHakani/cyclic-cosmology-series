# boyut59.py -- dimension counting: when is a brane-tension potential exactly critical?
# D total dimensions, d non-compact, k = D-d internal circles with radii R_i = e^{sigma_i}.
# String frame: S = int e^{-2phi}(R + 4 dphi^2);  d-dim dilaton phi_d = phi - (1/2) sum sigma_i.
# Einstein frame: (1/2)R - (1/2)(4/(d-2)) (dphi_d)^2 - (1/2) sum (dsigma_i)^2 - V.
# Source at string-loop order chi (2 sphere, 1 disk, 0 torus), filling the d dimensions and wrapping the
# internal directions with eps_i = 1:  rho_string = e^{-chi phi} prod R_i^{eps_i}.
# V = exp[c0 X0 + sum c_i X_i] with canonical X0 = 2 phi_d/sqrt(d-2), X_i = sigma_i.
# Scaling solution critical (kinetic domination, epsilon = d-1) at c^2 = 4(d-1)/(d-2).
import sympy as sp
d,D,chi,w=sp.symbols('d D chi w',positive=True)
k=D-d
c0=(2*d-chi*(d-2))/(2*sp.sqrt(d-2))
# w wrapped directions contribute (1-chi/2)^2 each, k-w unwrapped (chi/2)^2 each
c2=sp.simplify(c0**2+w*(1-chi/2)**2+(k-w)*(chi/2)**2)
crit=4*(d-1)/(d-2)
print("c^2 - c_crit^2 (general) =",sp.factor(sp.simplify(c2-crit)))
print("disk (chi=1):",sp.factor(sp.simplify((c2-crit).subs(chi,1))),"   -> zero iff D = 10, for every d and every wrapping w")
print("sphere (chi=2):",sp.factor(sp.simplify((c2-crit).subs(chi,2))),"   -> zero iff number of unwrapped directions k-w = 4")
print("torus (chi=0):",sp.factor(sp.simplify((c2-crit).subs(chi,0))))
print()
print("epsilon = c^2 (d-2)/4 for a disk-level brane, point-like in the internal space (critical value d-1):")
for DD in (10,11,26):
    print("  D=%d:"%DD," ".join("d=%d: %s (%s)"%(dd,sp.nsimplify((c2*(d-2)/4).subs({chi:1,w:0,D:DD,d:dd})),dd-1) for dd in range(3,10)))
print()
print("d=4, D=10, disk level, p-brane wrapping w=p-3 of six equal circles; projection on the two-modulus (s,t) plane")
print("  full moduli space: eps = c^2/2;  (s,t) plane: only the dilaton and the overall volume count")
for p in (3,5,7,9):
    ww=p-3
    full=sp.Rational(1,2)*c2.subs({chi:1,w:ww,D:10,d:4})
    proj=sp.Rational(1,2)*(c0.subs({chi:1,d:4})**2+sp.Rational((ww-3)**2,6))
    n=sp.Rational(9-p,4); m=sp.Rational(p+3,4)
    print("  p=%d: eps_full=%s  eps_(s,t)=%s   (n,m)=(%s,%s), n^2+m^2/3=%s"%(p,full,proj,n,m,n**2+m**2/3))
print()
print("d=4, sphere level (NS5-like, tension e^{-2phi}) wrapping w internal directions: eps_full =",
      ", ".join("w=%d: %s"%(ww,sp.Rational(1,2)*c2.subs({chi:2,w:ww,D:10,d:4})) for ww in range(0,7)))
print("point-like 3-brane at disk level in D dimensions, d=4: eps = 9/4 + (D-4)/8 ->",
      ", ".join("D=%d: %s"%(DD,sp.Rational(9,4)+sp.Rational(DD-4,8)) for DD in (9,10,11,12,26)))
