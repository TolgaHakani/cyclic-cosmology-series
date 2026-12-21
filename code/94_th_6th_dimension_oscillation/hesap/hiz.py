"""Constraint completion on Q=0 slice, source-free Einstein-sigma.
The probe is absent here. All quantities b=c=M6=1."""
import numpy as np
from scipy.special import roots_legendre
from scipy.linalg import solve as linear
from numpy.polynomial.legendre import legvander,legder,legval
from dinamik import solve,mode,bg
from kararlilik import table
def calc(N,d=.025,amp=.001,j=0):
    L,U=solve(40,d,.2)
    x=U[:,j].real
    L=L[j].real
    u=mode(np.linspace(-1,1,2001)[1:-1,None],40,d,.2,x)
    edges=mode(np.array([[-1+1.e-10],[1-1.e-10]]),40,d,.2,x)
    x=x*np.sign(u[3].mean())/max(np.max(abs(m[k])) for m in [u,edges] for k in [0,3,5])
    om2=amp**2*L
    def grid(n):
        z,w=roots_legendre(n)
        h,R,W,A,D,F,V,Fp,K=[k.ravel() for k in bg(z[:,None],d,.2)]
        p,p1,p2,u,u1,v,v1,v2,xi,xp=mode(z[:,None],40,d,.2,x)
        B=legvander(z,N);dx=-h[:,None]*legvander(z,N-1)@legder(np.eye(N+1))
        wt=w*W**2*R/h
        def G(co):
            xi0=xi+(3*u+v)*(dx@co)/(2*(B@co)*F)
            return (2*p*p+u*u+v*v+F*xi0**2)*om2/2
        return z,w,h,R,W,A,D,F,B,dx,wt,G
    z,w,h,R,W,A,D,F,B,dx,wt,G=grid(2*N+23)
    stiff=1.5*dx.T@((wt*W**2)[:,None]*dx)
    co=np.zeros(N+1);co[0]=1
    h20=(wt@G(co))/sum(wt)/3
    for _ in range(12):
        y=G(co)
        h2=wt@y/sum(wt)/3
        v=linear(stiff[1:,1:],B[:,1:].T@(wt*(y-3*h2)),assume_a='pos')
        xc=np.r_[1-(wt@(B[:,1:]@v))/sum(wt),v]
        diff=max(abs(co-xc))
        co=xc
        if diff<1e-16:break
    z,w,h,R,W,A,D,F,B,dx,wt,G=grid(2*N+39)
    X=B@co
    d1=dx@co
    d2=h*h*legval(z,legder(co,2))-z*legval(z,legder(co))
    # Independent spatial curvature difference, evaluating ln(A) directly
    A1=A+.5*d1/X
    residual=-1.5*(d2/X-(d1/X)**2+D*d1/X)-6*(A1-A)*(A1+A)+(3*h2-G(co))/(W**2*X)
    assert X.min()>0 and diff<1.e-13
    return [d,N,j,amp,np.sqrt(h20),np.sqrt(h2),min(X),max(X),max(abs(residual)),abs(wt@(X-1))/sum(wt)]
if __name__=='__main__':
    rows=[]
    for d in [.025,-.010773513306,.025129463019]:
        for amp in [.001,.005,.01]:
            for N in [8,16,24,36]:
                row=calc(N,d,amp)
                rows.append(row)
                if N==36:print(*row)
    table('hiz','delta N mode amp H_linear H_slice Xmin Xmax residual normerr',rows)
