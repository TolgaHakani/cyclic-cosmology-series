"""Scalar sector of the Einstein--sigma bulk. No probe stress. b=c=1.
Two independent regular polar bases. Primes here denote chi derivatives.
"""
import numpy as np
from scipy.special import roots_legendre,eval_jacobi
from scipy.linalg import eig
from scipy.special import roots_jacobi
def bg(z,d=.025,ep=.2):
    h=np.sqrt(1-z*z)
    B=1+d*h*h
    kap=ep/(1+2*d/3)
    W=1-kap*z*(1+d-d*z*z/3)
    R=h*B
    a=kap*R/W
    D=z*(1+3*d*h*h)/R
    K=(1-6*d+9*d*h*h)/B
    Kp=2*d*h*z*(8+6*d)/B**2
    ap=a*(D-a)
    F=K-2*a*D+3*a*a
    Fp=Kp+2*a*K+2*a*a*D+6*a*ap
    V=-4*a*D-6*a*a
    return h,R,W,a,D,F,V,Fp,K
def basis(z,N,alt=False):
    h=np.sqrt(1-z*z)
    def jac(n,b,k):
        if n<k:return z*0
        f=1
        for i in range(k):f*=.5*(n+2*b+1+i)
        return f*eval_jacobi(n-k,b+k,b+k,z)
    def block(n,b,t):
        Y,Yz,Yzz=[np.column_stack([jac(i,b,k) for i in range(n)]) for k in range(3)]
        if t:
            Y,Yz,Yzz=h*h*Y,h*h*Yz-2*z*Y,h*h*Yzz-4*z*Yz-2*Y
        return [Y,-h*Yz,h*h*Yzz-z*Yz]
    X=block(N+1,-.5 if alt else 0,False)
    S=block(N-1,-.5 if alt else 2,True)
    return [np.hstack((m,0*n)) for m,n in zip(X,S)]+[np.hstack((0*m,n)) for m,n in zip(X,S)]
def matrices(z,N,d,ep,alt=False):
    h,R,W,a,D,F,V,Fp,K=bg(z,d,ep)
    p,p1,p2,s,s1,s2=basis(z,N,alt)
    u=-p+s;u1=-p1+s1
    v=-p-s;v1=-p1-s1;v2=-p2-s2
    xi=(-3*p1-v1+(3*a+D)*u+(a-D)*v)/F
    ext=-p2-(8*a+D)*p1-a*(v1-u1)-V*u-2*a*F*xi
    az=-v2-(2*D+4*a)*v1-D*(4*p1-u1)-2*u*(F+V/2)-(Fp+2*(D+a)*F)*xi+2*F*v
    return [ext,-ext-az,p/W**2,s/W**2]
def solve(N=24,d=.025,ep=.2,alt=False):
    if alt:
        z=np.cos(np.pi*(np.arange(N+1)+.5)/(N+1))[:,None]
        z2=np.cos(np.pi*(np.arange(N-1)+.5)/(N-1))[:,None]
        A,_,B,_=matrices(z,N,d,ep,True)
        _,C,_,D=matrices(z2,N,d,ep,True)
    else:
        z,w=roots_legendre(2*N+12);z=z[:,None]
        X,Y,P,S=matrices(z,N,d,ep)
        M=P[:,:N+1].T*w
        T=S[:,N+1:].T*w
        A=M@X;B=M@P;C=T@Y;D=T@S
    L,U=eig(np.vstack((A,C)),np.vstack((B,D)))
    idx=L.real.argsort()
    return L[idx],U[:,idx]
if __name__=='__main__':
    for d,ep in [(0,0),(0,.2),(.025,.2)]:
        for alt in [False,True]:
            for n in [10,22,36]:
                l,U=solve(n,d,ep,alt);print(d,ep,n,alt,l[:7])
def mode(z,N,d,ep,x):
    a=basis(z,N)
    p,p1,p2,s,s1,s2=[i@x for i in a]
    h,R,W,A,D,F,V,Fp,K=[k.ravel() for k in bg(z,d,ep)]
    u=-p+s;u1=-p1+s1;v=-p-s;v1=-p1-s1;v2=-p2-s2
    xi=(-2*p1+s1-4*A*p+2*(A+D)*s)/F
    Ap=A*(D-A);Dp=-K-D*D
    xp=(-2*p2+s2-4*Ap*p-4*A*p1+2*(Ap+Dp)*s+2*(A+D)*s1-Fp*xi)/F
    return p,p1,p2,u,u1,v,v1,v2,xi,xp
def test(z,N,d,ep,x,l):
    p,p1,p2,u,u1,v,v1,v2,xi,xp=mode(z,N,d,ep,x)
    h,R,W,A,D,F,V,Fp,K=[k.ravel() for k in bg(z,d,ep)]
    ext=-p2-(8*A+D)*p1-A*(v1-u1)-V*u-2*A*F*xi-l*p/W**2
    az=-v2-(2*D+4*A)*v1-D*(4*p1-u1)-2*u*(F+V/2)-(Fp+2*(D+A)*F)*xi+2*F*v-l*v/W**2
    xx=-4*(p2+2*A*p1-A*u1)-v2-2*D*v1+D*u1-u*V-l*u/W**2-(Fp+2*A*F)*xi-2*F*xp
    return [max(abs(a)) for a in (ext,az,xx)]
