"""5D covariant residuals in k=1 units. Extract Q and Q*s coefficients."""
import sympy as sy
from functools import lru_cache
t,z=sy.symbols('t z')
q,h=sy.symbols('q h')
b,f= (sy.Function(n)(z) for n in ('b','f'))
R,Q= (sy.Function(n)(t) for n in ('R','Q'))
s=sy.Function('s')(t,z)
P=b**2*f
X=sy.sqrt(3)*b**2*f.diff(z)/2
A=-sy.log(b)
logs=[A-3*h*s-q*P*Q/2]+[A+sy.log(R)+h*s-q*P*Q/2]*3+[A+q*P*Q]
phi=sy.sqrt(3)*z+q*X*Q
# V=6(1-r^2)-9 b(phi/sqrt(3))^2/2
B=b+q*X*Q*b.diff(z)/sy.sqrt(3)
Bp=b.diff(z)+q*X*Q*b/sy.sqrt(3)
V=6*(b**2-b.diff(z)**2)-9*B**2/2
Vp=-3*sy.sqrt(3)*B*Bp
ids=range(5)
def d(e,i):return e.diff(t if i==0 else z) if i in (0,4) else sy.S.Zero
def jet(e):
    e=sy.expand(e)
    return e.coeff(q,0).coeff(h,0)+q*e.coeff(q,1).coeff(h,0)+h*e.coeff(q,0).coeff(h,1)+q*h*e.coeff(q,1).coeff(h,1)
def metric(i,power=1):
    a=2*power*logs[i]
    return (-1 if i==0 else 1)*sy.exp(a.subs({h:0,q:0}))*(1+q*a.diff(q))*(1+h*a.diff(h))
@lru_cache(None)
def G(i,j,k):
    v=sy.S.Zero
    if i==k:v+=d(logs[i],j)
    if i==j:v+=d(logs[i],k)
    if j==k:v-=metric(j)*metric(i,-1)*d(logs[j],i)
    return jet(v)
def E(i,j):
    val=sum(d(G(m,i,j),m)-d(G(m,i,m),j)+sum(
        G(m,m,l)*G(l,i,j)-G(m,j,l)*G(l,i,m) for l in ids) for m in ids)
    return val-d(phi,i)*d(phi,j)-(2*metric(i)*V/3 if i==j else 0)
def scalar():
    return sum(metric(i,-1)*(d(d(phi,i),i)-sum(G(m,i,i)*d(phi,m) for m in ids)) for i in ids)-Vp
L=sy.Symbol('lambda')
ff=(2-L)*f-b.diff(z)*f.diff(z)/b
rules=[(f.diff(z,3),ff.diff(z)),(f.diff(z,2),ff),(b.diff(z,3),b.diff(z)),(b.diff(z,2),b),
       (Q.diff(t,2),-3*R.diff(t)*Q.diff(t)/R-L*Q)]
def pair(e):
    lin=sy.expand(e).coeff(q,1)
    return [sy.factor(lin.coeff(h,i).subs(rules)) for i in [0,1]]
U=L*Q*s-Q.diff(t)*s.diff(t)
D=Q*(P*s.diff(z,2)+(P.diff(z)-3*b.diff(z)*P/b)*s.diff(z))
Y=sy.Symbol('Y')
rules[-1]=(rules[-1][0],rules[-1][1]+Y)
keys=('tz','tt','xx/R^2','zz','scalar')
vac=(0,P*Y/2,-P*Y/2,P*Y,-b**2*X*Y)
mix=(9*P*Q.diff(t)*s.diff(z),-3*P*U+9*D,3*P*U+3*D,-6*P*U,6*b**2*X*U)
values=[]
for name,expr,v0,m0 in zip(keys,[E(0,4),E(0,0),E(1,1)/R**2,E(4,4),scalar()],vac,mix):
    v,m=pair(expr)
    assert sy.simplify(v-v0)==0
    assert sy.simplify(m.subs(Y,0)-m0)==0
    values.append((v,m))
    print(name,'vacuum and mixed coefficients OK')
weight=3*P**2+2*X**2
p0=-3*P*values[3][0]+2*values[4][0]*X/b**2
p1=-3*P*values[3][1]+2*values[4][1]*X/b**2
assert sy.simplify(p0+weight*Y)==0
assert sy.simplify(p1-6*weight*(U-s*Y))==0
assert sy.simplify(weight/b**3-3*b*(f**2+f.diff(z)**2/2))==0
print('Off-shell bulk projection and normalized weight OK')
