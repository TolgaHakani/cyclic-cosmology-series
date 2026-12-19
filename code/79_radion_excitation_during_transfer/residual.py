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
for name,e,vac,mix,bg in [
 ('tz',E(0,4),0,9*P*Q.diff(t)*s.diff(z),-3*s.diff(t,z)-12*R.diff(t)*s.diff(z)/R),
 ('zz',E(4,4),P*Y,6*P*(s*Y-U),0)]:
    x,y=pair(e)
    e0=sy.expand(e.subs(q,0))
    assert sy.simplify(e0.coeff(h,0).subs(rules))==0
    print(name,'shear only:',sy.factor(e0.coeff(h,1)))
    assert sy.simplify(e0.coeff(h,1)-bg)==0
    assert sy.simplify(x-vac)==sy.simplify(y-mix)==0
    print(name,'Q:',x,'mixed:',y)
rho,p,w,M=sy.symbols('rho p w M')
a=w*rho/(6*M)
n=-w*(2*rho+3*p)/(6*M)
assert sy.expand((a-n)/4-w*(rho+p)/(8*M))==0
assert sy.expand((3*a+n)/4-w*(rho-3*p)/(24*M))==0
print('Israel shear and trace split OK')
# Common slice perturbation chi, using s as its symbolic placeholder
logs[0]=A+h*s-q*P*Q/2
G.cache_clear()
for name,e,bg,mix in [
 ('tz',E(0,4),-3*s.diff(t,z),3*P*Q.diff(t)*s.diff(z)),
 ('zz',E(4,4),-4*(s.diff(z,2)-b.diff(z)/b*s.diff(z)),
 2*P*((L*Q-Y)*s+Q.diff(t)*s.diff(t))+8*P.diff(z)*Q*s.diff(z))]:
    assert sy.simplify(sy.expand(e.subs(q,0)).coeff(h,1)-bg)==0
    assert sy.simplify(pair(e)[1]-mix)==0
    print(name,'common trace perturbation OK')
H,dust,rad,gamma=sy.symbols('H dust rad gamma')
assert sy.expand((-3*H-gamma)*dust+gamma*dust-4*H*rad+4*H*(rad+3*dust/4))==0
print('combined background tz cancellation OK')
# chi contribution and off-shell scalar response
assert sy.simplify(sy.expand(scalar().subs(q,0)).coeff(h,1)-4*sy.sqrt(3)*b*b*s.diff(z))==0
assert sy.simplify(pair(scalar())[0]+b*b*X*Y)==0
I=sy.Function('I')(z)
p=b.diff(z)/b
Fp=b**3*I
def red(e):return sy.factor(e.doit().subs(I.diff(z),b**-3).subs(b.diff(z,2),b))
assert red((12*P*(Fp.diff(z)-p*Fp)+8*sy.sqrt(3)*X*Fp)/b**3-12*(P*I).diff(z))==0
G0=(1+2*p*Fp)/b**2
assert red(G0.diff(z)-2*b*I)==0
assert red((2*b**2*I).diff(z)-2*b*G0)==0
assert sy.simplify(-P.diff(z)/2+p*P+X/sy.sqrt(3))==0
g,e=sy.symbols('g e')
for sign in [1,-1]:
    bc=(X.diff(z)-sy.sqrt(3)*P-(p+sign*g)*X).subs(rules).subs(f.diff(z),-sign*L*f/g)
    assert sy.simplify(bc)==0
print('Scalar, total derivative, Riesz identity and both endpoint conditions OK')
