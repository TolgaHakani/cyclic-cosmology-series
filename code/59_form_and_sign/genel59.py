# genel59.py -- general structure of the F-term potential for power-law superpotentials; D-terms; critical monomial with Kaehler correction
import sympy as sp, numpy as np
S,Sb,T,Tb=sp.symbols('S Sb T Tb',positive=True); s,t=sp.symbols('s t',positive=True)
real={S:s,Sb:s,T:t,Tb:t}
def Vpot(K,W,Wb):
    f=[S,T]; fb=[Sb,Tb]
    G=sp.Matrix(2,2,lambda i,j: sp.diff(K,f[i],fb[j])); Gi=G.inv()
    D=[sp.diff(W,x)+sp.diff(K,x)*W for x in f]; Db=[sp.diff(Wb,x)+sp.diff(K,x)*Wb for x in fb]
    return sp.exp(K)*(sum(Gi[j,i]*D[i]*Db[j] for i in range(2) for j in range(2))-3*W*Wb)
K0=-sp.log(S+Sb)-3*sp.log(T+Tb)
def mono(nn,mm,X,Y): return X**((1-nn)/2)*Y**((3-mm)/2)
print("A) pair coefficient for monomials (n1,m1),(n2,m2)")
n1,m1,n2,m2,A,B=sp.symbols('n1 m1 n2 m2 A B',real=True)
W=A*mono(n1,m1,S,T)+B*mono(n2,m2,S,T); Wb=A*mono(n1,m1,Sb,Tb)+B*mono(n2,m2,Sb,Tb)
V=sp.expand(sp.simplify(Vpot(K0,W,Wb).subs(real)*16))
cAB=sp.simplify(V.coeff(A,1).coeff(B,1)*s**((n1+n2)/2)*t**((m1+m2)/2))
print("   AB coefficient - 2(n1 n2 + m1 m2/3 - 3) =",sp.simplify(cAB-2*(n1*n2+m1*m2/3-3)))
print("B) numerical check, 4 random monomials: V = e^{-k r}[(k^2-3)P^2+Q^2] when all share k along a direction")
rng=np.random.default_rng(59)
for k in (1.2,np.sqrt(3),2.1):
    th=rng.uniform(0,np.pi/2); u=np.array([np.cos(th),np.sin(th)]); e=np.array([-u[1],u[0]])
    w=rng.uniform(-1,1,4); Ai=rng.uniform(-1,1,4); v=k*u[None,:]+w[:,None]*e[None,:]
    r=rng.uniform(0,3,2)
    Vd=sum(Ai[i]*Ai[j]*(v[i]@v[j]-3)*np.exp(-(v[i]+v[j])@r/2) for i in range(4) for j in range(4))
    P=sum(Ai*np.exp(-w*(e@r)/2)); Q=sum(Ai*w*np.exp(-w*(e@r)/2))
    print("   k^2=%.3f  direct=%.6e  formula=%.6e"%(k*k,Vd,np.exp(-k*(u@r))*((k*k-3)*P*P+Q*Q)))
print("C) D-term with FI term xi = a1/t - b1/s and f = S:  V_D = xi^2/(2 s)")
a1,b1=sp.symbols('a1 b1',positive=True)
VD=sp.expand((a1/t-b1/s)**2/(2*s)); print("  ",VD,"  -> terms (1,2),(2,1),(3,0); perfect square")
print("D) critical monomial W=(T^3/S)^(1/4) with K0 + c X^a Y^b, first order in c")
a,b,c=sp.symbols('a b c',real=True)
K=K0+c*(S+Sb)**a*(T+Tb)**b
W=mono(sp.Rational(3,2),sp.Rational(3,2),S,T); Wb=mono(sp.Rational(3,2),sp.Rational(3,2),Sb,Tb)
V=Vpot(K,W,Wb).subs(real)
V1=sp.simplify(sp.diff(V,c).subs(c,0)); print("   V at c=0:",sp.simplify(V.subs(c,0)))
f=sp.factor(sp.simplify(V1*16*s**sp.Rational(3,2)*t**sp.Rational(3,2)/((2*s)**a*(2*t)**b))); print("   V1 = f * s^(-3/2) t^(-3/2) X^a Y^b /16,  f =",f)
g=sp.symbols('gamma',real=True)
fg=sp.simplify(f.subs({a:-g/3,b:g})); print("   family a=-gamma/3, b=gamma (X^aY^b = (2g_h^2)^(gamma/3)... power of coupling): f =",sp.factor(fg), " series:",sp.series(fg,g,0,3))
