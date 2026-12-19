"""All lengths in D. Inputs satisfy the translation tests."""
from math import pi,sqrt,asin,acos,hypot
from scipy.integrate import quad
from scipy.optimize import brentq
H=sqrt(3)/2
def root(t):return sqrt(max(0.,t))
def cap(r,d):
    if r<=d:return 0.
    return r*r*acos(d/r)-d*root(r*r-d*d)
def disk(a,c,square):
    r=root(1-c*c)
    if r>=a/sqrt(2 if square else 3):return 0.
    return 1-(pi*r*r-(4 if square else 6)*cap(r,a/2))/(a*a*(1 if square else H))
def primitive(x,r):
    if r==0:return 0.
    x=min(max(0.,x),r)
    return (x*root(r*r-x*x)+r*r*asin(x/r))/2
def corner(p,q,r):
    # area in rectangle outside disk
    if p<=0 or q<=0 or p*p+q*q<=r*r:return 0.
    if r==0:return p*q
    u=min(p,root(r*r-q*q))
    return max(0.,(p-u)*q-primitive(p,r)+primitive(u,r))
def hw(a,b,c,tol=1e-10):
    A,B,C=[root(1-v*v) for v in (a,b,c)]
    def area(x):
        return corner(b-root(C*C-(a-x)**2),c-root(B*B-x*x),A)
    pts=[x for x in [a-C,B,a-root(C*C-b*b),root(B*B-c*c)] if 0<x<a]
    return quad(area,0,a,points=pts,epsabs=tol*a*b*c,epsrel=tol,limit=180)[0]/(a*b*c)
def wedge(a,c,square):
    if c>=.5:return disk(a,c,square)
    # integrate between lower and upper circular arcs in the symmetry sector
    h=a/2; k=1 if square else 1/sqrt(3)
    r=root(1-c*c);s=root(1-4*c*c)/sqrt(2 if square else 3)
    t=0 if square else root(1-9*c*c)/2
    if r>=h*hypot(1,k):return 0.
    def height(x):
        return max(0.,min(k*x,k*h-root(s*s-(h-x)**2))-max(root(r*r-x*x),root(t*t-(h-x)**2)))
    pts=[r/hypot(1,k),r,h-s,h-t,h-s/hypot(1,k)]
    # intersections of the lower and upper circles and switching points
    for X,Y,R in [(h,k*h,s),(h,0,t)]:
        d=hypot(X,Y)
        u=(r*r-R*R+d*d)/(2*d)
        v=root(r*r-u*u)
        pts.extend([(u*X+sign*v*Y)/d for sign in (-1,1)])
    if t:pts.extend([(h+sign*root((1+k*k)*t*t-h*h*k*k))/(1+k*k) for sign in (-1,1)])
    return quad(height,0,h,points=[p for p in pts if 0<p<h],epsabs=2e-13,limit=100)[0]*2/(k*h*h)
