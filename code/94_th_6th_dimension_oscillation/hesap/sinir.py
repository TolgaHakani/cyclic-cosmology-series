"""Integer enclosures for H94. Only Python standard library, no floats.
N equal sectors in theta. cos nodes by repeated half-angle and reflection.
I(lo,hi) stores the closed interval [lo/S,hi/S]."""
from math import isqrt
S=10**24
class I:
    __slots__=('a','b')
    def __init__(self,a,b):
        assert a<=b
        self.a,self.b=a,b
    def __add__(self,o):
        o=asI(o)
        return I(self.a+o.a,self.b+o.b)
    __radd__=__add__
    def __neg__(self):return I(-self.b,-self.a)
    def __sub__(self,o):return self+(-o)
    def __rsub__(self,o):return (-self)+o
    def __mul__(self,o):
        o=asI(o)
        p=[self.a*o.a,self.a*o.b,self.b*o.a,self.b*o.b]
        return I(min(p)//S,-((-max(p))//S))
    __rmul__=__mul__
    def __truediv__(self,o):
        o=asI(o)
        assert o.a>0
        return self*I(S*S//o.b,-((-S*S)//o.a))
    def __rtruediv__(self,o):return asI(o)/self
    def sqrt(self):
        assert self.a>=0
        return I(isqrt(S*self.a),isqrt(S*self.b)+1)
    def __pow__(self,k):
        v=asI(1)
        for _ in range(k):v=v*self
        return v
    def __str__(self):
        return '[%d,%d]/%d'%(self.a,self.b,S)
def asI(x):
    if isinstance(x,I):return x
    assert isinstance(x,int)
    return I(x*S,x*S)
def root(a,b):
    # Sign of (1-z^2)(e^2-W^8)-j^2 W^2 for e=3/2, j=2/5, W=1-z/5.
    def f(z):
        w=5*S-z
        return 25*(S*S-z*z)*(9*(5*S)**8-4*w**8)-16*w*w*S*S*(5*S)**6
    assert f(a)*f(b)<0
    while b-a>1:
        m=(a+b)//2
        if not f(m):return I(m,m)
        if f(m)*f(a)>0:a=m
        else:b=m
    return I(a,b)
def nodes(n):
    if n==2:return [asI(1),asI(0),asI(-1)]
    assert n>2 and n%2==0
    h=[((1+c)/2).sqrt() for c in nodes(n//2)[:-1]]
    return h+[asI(0)]+[-c for c in h[::-1]]
def certify(n=2048):
    l,u=root(-S,0),root(0,S)
    ep=asI(1)/5
    hi,lo=1-ep*l,1-ep*u
    m=(hi**4+lo**4)/2
    J=(asI(4)/25)/m
    def s(a,b):return (a+b)*(a*a+b*b)
    C=nodes(n)
    ans=[asI(0),asI(0)]
    for i in range(n):
        z=(l+u+(u-l)*I(C[i+1].a,C[i].b))/2
        a=1-ep*z
        d=2*ep**2*(hi**2+lo**2+a*a+hi*lo+a*(hi+lo))
        d+=J*((1-ep)**2/(2*(1-l)*(1-z)*(1-u))+(1+ep)**2/(2*(1+l)*(1+z)*(1+u)))
        q=ep**2*s(hi,a)*s(a,lo)
        for r in (0,1):
            ans[r]+=J.sqrt()*a/(((1-z*z)**3*(d+q/(m+r))).sqrt())
    left,right=[v/n for v in ans]
    print('l,u',l,u)
    print('N',n,'rho(0)',left,'rho(1)',right)
    assert 3*left.b<2*S<3*right.a
    print('rho(0) < 2/3 < rho(1) certified')
if __name__=='__main__':certify()
