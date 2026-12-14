# isaret59.py -- sign of the edge potential: order counting and N=1 supergravity structure
import sympy as sp
S,Sb,T,Tb=sp.symbols('S Sb T Tb',positive=True)
s,t=sp.symbols('s t',positive=True)
real={S:s,Sb:s,T:t,Tb:t}
def Vpot(K,W,Wb):
    f=[S,T]; fb=[Sb,Tb]
    G=sp.Matrix(2,2,lambda i,j: sp.diff(K,f[i],fb[j])); Gi=G.inv()
    D=[sp.diff(W,x)+sp.diff(K,x)*W for x in f]
    Db=[sp.diff(Wb,x)+sp.diff(K,x)*Wb for x in fb]
    return sp.exp(K)*(sum(Gi[j,i]*D[i]*Db[j] for i in range(2) for j in range(2))-3*W*Wb)
K0=-sp.log(S+Sb)-3*sp.log(T+Tb)
print("1) order counting (heterotic string frame rho=M_s^4 g^a R^b -> n=(a+4)/2, m=-(3a+b)/2)")
for name,a,b in [("type I disk, D3 (g_I^-1)",-1,0),("type I one loop on D3: annulus+Moebius (g_I^0)",-2,0),("type I two loops (g_I^1)",-3,0)]:
    n=sp.Rational(a+4,2); m=-sp.Rational(3*a+b,2); print("  %-48s (n,m)=(%s,%s) eps=%s"%(name,n,m,n**2+m**2/3))
print("2) one monomial W=S^p T^q")
p,q=sp.symbols('p q',real=True)
V=sp.simplify(Vpot(K0,S**p*T**q,Sb**p*Tb**q).subs(real))
n=-(2*p-1); m=-(2*q-3)
pref=s**(2*p-1)*t**(2*q-3)/16
print("  V/(s^-n t^-m /16) - (n^2+m^2/3-3) =",sp.simplify(V/pref-(n**2+m**2/3-3)))
print("3) two monomials, exponents (3/2+x,3/2+y) and (3/2-x,3/2-y), real amplitudes A,B")
x,y,A,B=sp.symbols('x y A B',real=True)
def mono(nn,mm,X,Y): return X**((1-nn)/2)*Y**((3-mm)/2)
n1,m1,n2,m2=sp.Rational(3,2)+x,sp.Rational(3,2)+y,sp.Rational(3,2)-x,sp.Rational(3,2)-y
W=A*mono(n1,m1,S,T)+B*mono(n2,m2,S,T); Wb=A*mono(n1,m1,Sb,Tb)+B*mono(n2,m2,Sb,Tb)
V=sp.expand(sp.simplify(Vpot(K0,W,Wb).subs(real)*16))
cA=sp.simplify(V.coeff(A,2)*s**n1*t**m1); cB=sp.simplify(V.coeff(B,2)*s**n2*t**m2)
cAB=sp.simplify(V.coeff(A,1).coeff(B,1)*s**sp.Rational(3,2)*t**sp.Rational(3,2))
qq=x**2+y**2/3; l=3*x+y
print("  A^2 coeff -(q+l):",sp.simplify(cA-(qq+l)),"  B^2 coeff -(q-l):",sp.simplify(cB-(qq-l)),"  AB coeff +2q:",sp.simplify(cAB+2*qq))
print("  determinant (q+l)(q-l)-q^2 = -l^2 ; co-scaling along attractor needs 3x+y=0 -> perfect square")
print("  case W0 + c (T^3/S)^(1/2): x=-1/2,y=3/2, l=",(-sp.Rational(1,2))*3+sp.Rational(3,2))
print("4) constant W0 with corrected Kaehler potential K0 + c (S+Sb)^a (T+Tb)^b, first order in c")
a,b,c,W0=sp.symbols('a b c W0',real=True)
K=K0+c*(S+Sb)**a*(T+Tb)**b
V=Vpot(K,W0,W0).subs(real)
V1=sp.simplify(sp.diff(V,c).subs(c,0)); V0=sp.simplify(V.subs(c,0))
print("  V0 =",V0)
ratio=sp.simplify(V1/(V0*(2*s)**a*(2*t)**b)); print("  V1/(V0 X^a Y^b) =",sp.factor(ratio))
print("  a=-1/2,b=3/2 (delta K ~ g_h):",ratio.subs({a:-sp.Rational(1,2),b:sp.Rational(3,2)}), " scaling: s^(-3/2) t^(-3/2)")
for nm,aa,bb in [("g_h^2 (heterotic one loop)",-1,3),("1/t (alpha')",0,-1),("1/t^3 (alpha'^3)",0,-3),("1/s",-1,0)]:
    print("  %-28s a=%s b=%s factor=%s -> (n,m)=(%s,%s)"%(nm,aa,bb,ratio.subs({a:aa,b:bb}),1-aa,3-bb))
