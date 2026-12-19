"""Independent Kraus and affine tests. All random draws are synthetic."""
import numpy as np
from modes import save
from math import sqrt,log,ceil
I=np.eye(2,dtype=complex)
X=np.array([[0,1],[1,0]],complex)
Y=np.array([[0,-1j],[1j,0]])
Z=np.diag([1.,-1.])
P=np.array([X,Y,Z])
def bloch(r):return (I+np.tensordot(r,P,axes=1))/2
def coords(q):return np.trace(P@q,axis1=1,axis2=2).real
def apply(K,q):return sum(k@q@k.conj().T for k in K)
def partial(p):return [sqrt((1+p)/2)*X,sqrt((1-p)/2)*Y]
def pull(p):
    k=[sqrt(p)*I]
    for a,t in enumerate([.7,.3]):
        for b in range(2):
            d=np.zeros((2,2));d[a,b]=sqrt((1-p)*t);k.append(d)
    return k
def run():
    rng=np.random.default_rng(8201)
    rows=[];prob=[]
    for p in [.2,.6,.9,.99]:
        for name,K,A,c,dim in [
          ('unitary',[X],np.diag([1.,-1,-1]),np.zeros(3),3),
          ('partial',partial(p),np.diag([p,-p,-1]),np.zeros(3),1),
          ('pull',pull(p),np.eye(3)*p,np.array([0,0,.4*(1-p)]),0)]:
            assert np.allclose(sum(k.conj().T@k for k in K),I)
            T=np.column_stack([coords(apply(K,B/2)) for B in P])
            assert np.max(abs(T-A))<1e-14
            assert np.max(abs(coords(apply(K,I/2))-c))<1e-14
            assert sum(abs(abs(np.linalg.eigvals(T))-1)<1e-12)==dim
            for n in [1,2,8,32,100]:
                err=0.
                for _ in range(12):
                    r=rng.normal(size=3);r=r/np.linalg.norm(r)
                    q=bloch(r)
                    for j in range(n):q=apply(K,q)
                    expected=np.linalg.matrix_power(A,n)@r
                    if name=='pull':expected[2]+=.4*(1-p**n)
                    err=max(err,max(abs(coords(q)-expected)))
                assert err<1e-12
                rows.append(dict(model=name,p=p,n=n,dimension=dim,max_error=err,transverse=p**n if dim<3 else 1))
        for j in range(-50,51):
            q=bloch([0,0,.75*(-1.)**j])
            assert np.allclose(apply(partial(p),q),bloch([0,0,-.75*(-1.)**j]))
        resp=coords(apply(partial(p),bloch([1,0,0])))[0]
        assert abs(resp-p)<1e-14
        prob.append(dict(p=p,depth=ceil(log(.01)/log(p)),x_plus=(1+resp)/2,sd1000=sqrt((1-p*p)/1000)))
    save('channels',rows);save('probe',prob)
    # Classical stationary two-state trajectories. Transition events are i.i.d.
    rows=[]
    for p in [.2,.6,.9]:
        N=100000
        step=np.where(rng.random(N)<(1+p)/2,1,-1)
        s=np.r_[rng.choice([-1,1]),step].cumprod()
        estimate=(s[:-1]*s[1:]).mean()
        rows.append(dict(p=p,N=N,mean=s.mean(),lag=estimate,sd=sqrt((1-p*p)/N)))
    save('noise',rows)
    rows=[]
    for d in [2,3,4,8]:
        U=np.roll(np.eye(d),1,axis=0)
        W=rng.normal(size=(d,d))+1j*rng.normal(size=(d,d))
        B=W@W.conj().T
        v=np.sqrt(B.diagonal().real)
        C=.8*B/np.outer(v,v)+.2*np.eye(d)
        assert np.linalg.eigvalsh(C).min()>0 and np.allclose(C.diagonal(),1)
        q=np.diag(np.arange(1,d+1)/sum(range(1,d+1)))
        hist=[]
        for j in range(d):
            hist.append(q.diagonal());q=U@(q*C)@U.T
            assert np.allclose(q,np.roll(np.diag(hist[0]),(j+1,j+1),axis=(0,1)))
        rows.append(dict(d=d,rank=np.linalg.matrix_rank(np.array(hist)),invisible=d*(d-1),directions=d*d-1,max_coherence=max(abs((C-np.eye(d)).ravel()))))
    save('dimension',rows)
if __name__=='__main__':run()
