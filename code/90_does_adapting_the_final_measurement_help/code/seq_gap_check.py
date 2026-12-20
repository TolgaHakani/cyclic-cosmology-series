"""Exact checks for the adaptive bound at p=2/3. Run with Python + sympy."""
import sympy as sp

I, X, Z = sp.eye(2), sp.Matrix([[0, 1], [1, 0]]), sp.diag(1, -1)
K = sp.kronecker_product
r, k, u, v, x, e = sp.symbols('r k u v x e', real=True)
y, h = r**2, 1-r**2
a, b = 3-e*y*h, r*(2+2*e*h)
# All matrices below are scaled by 3.
W0 = a*I+b*X+k*Z
G = 2*I+3*r*X
Q = G+2*k*Z
W = K(I,W0)

def reduce_k(q):
    return sp.expand(sp.expand(q).subs(k**2,h))

lower = e*y*h*(2-e*h*(4-y))
for F, s in [(Q,16),(G,24)]:
    upper = h*(s-30*e*y-e**2*y*h*(4-y))
    assert reduce_k((W0-F).det()-lower)==0
    assert reduce_k((W0+F).det()-upper)==0

def charpoly(u1,u2):
    A = W-K(u1*Z,G)-K(u2*X,2*k*Z)
    return (x*sp.eye(4)+A).det(method='berkowitz')

# Evaluate at w=v^2=1-u^2, relative to v=0.
w = v**2
diff = sp.expand(charpoly(u,v)-charpoly(1,0)).subs(u**2,1-w)
formula = w*(26*y*x**2+4*y*(15-24*e+e*y*(11+13*y))*x
             +2*y*h*(20-e*(80-10*y)+e**2*h*(13*y**2+68*y+32)))+25*y**2*w**2
assert reduce_k(diff-formula)==0

# Exact nonnegative lower bounds on the brackets and traces, 0<=y,h<=1.
c=sp.Rational(1,4)
assert 1-c>0
assert 2-4*c>0
assert 16-30*c-4*c**2>0
assert 15-24*c>0
assert 20-80*c>=0
assert sp.expand(sp.trace(W).subs(e,c)/12-(1-y*h/12))==0
print('All four 2 x 2 determinants, 4 x 4 polynomial identity and trace checked exactly.')
print('At p=2/3, the normalized branch bound is 1-r^2*(1-r^2)/12.')
