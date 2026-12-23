"""Real Jacobian of the two-mode quadratic field at the resonant ray."""
import sympy as s
x,y,u,v,t=s.symbols('x y u v t',real=True)
A=x+s.I*y;B=u+s.I*v
for sign in (-1,1):
 h=s.symbols('h',real=True, positive=True)
 a=sign*h;b=-4*a;gamma=2*h
 qa=-s.I*b*s.conjugate(A)*B;qb=-s.I*a*A**2
 field=s.Matrix([*qa.as_real_imag(),*qb.as_real_imag()])
 Y=s.Matrix([1/gamma,0,0,1/b])
 at=dict(zip([x,y,u,v],Y))
 assert (field.subs(at)-Y).applyfunc(s.simplify)==s.zeros(4,1)
 L=s.eye(4)-field.jacobian([x,y,u,v]).subs(at)
 assert s.expand(L.charpoly(t).as_expr().subs(next(iter(L.charpoly(t).as_expr().free_symbols)),t)-(t+1)*t*(t-2)*(t-3))==0
 print(sign,L,s.factor(L.charpoly().as_expr()))
