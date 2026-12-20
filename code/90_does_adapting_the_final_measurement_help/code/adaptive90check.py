"""Check the last-POVM contraction and p=2/3 certificate independently.
Usage: python adaptive90check.py. Requires numpy only; no network or I/O.
"""
import numpy as np

rng = np.random.default_rng(9001)
I = np.eye(2)
Z = np.diag([1., -1.])
X = np.array([[0., 1.], [1., 0.]])
Y = np.array([[0., -1j], [1j, 0.]])
kron = np.kron
U = np.diag([1., 1j]) @ (Z + X)/np.sqrt(2.)
V = np.eye(4)[:,[1,2]]
L = kron(I,V)
P4 = np.eye(4)[:,[0,3,1,2]] @ np.diag([1.,1.,1.,-1.])
T = kron(I,U).conj().T @ P4 @ kron(I,(Z+X)/np.sqrt(2.))
p = 2./3

def sig(v):
    return v[0]*Z + v[1]*X

def povm(i):
    if i%4==0:
        # binary projective on a random pair of labels
        a = rng.uniform(-np.pi,np.pi)
        q = X*np.cos(a) + Y*np.sin(a)
        return np.array([(I+q)/2,(I-q)/2,0*I])[rng.permutation(3)]
    if i%4==1:
        # planar rank-one trine
        return np.array([(I+X*np.cos(a)+Y*np.sin(a))/3 for a in
                         rng.uniform(-np.pi,np.pi)+np.arange(3)*2*np.pi/3])
    m=1 if i%4==2 else 3
    A=rng.normal(size=(3*m,2))+1j*rng.normal(size=(3*m,2))
    B=np.linalg.qr(A)[0].reshape(3,m,2)
    return B.conj().transpose(0,2,1)@B

def test(i):
    r=rng.uniform() if i%23 else (i//23)%2
    k=np.sqrt(1-r*r); t=p*k
    theta=rng.uniform(-np.pi,np.pi)
    c,s=np.cos(theta),np.sin(theta)
    R=np.array([[c,-s],[s,c]])
    A0=r*I + p*Z
    K=kron(A0,X)+t*kron(X,Y)
    H=kron(A0,c*X+s*Y)+t*kron(X,s*X-c*Y)
    F=povm(i)
    # Direct contraction in the physical output x record 3 x record 4
    C=L@np.array([K,-K,H])@L.T
    D=T.conj().T @ np.einsum('jambn,jnm->ab',C.reshape((3,4,2,4,2)),F) @ T
    v=np.einsum('jmn,knm->jk',F,np.array([X,Y])).real/2
    Q=p*I+r*X+t*Z
    P=p*I+r*X-t*Z
    W=kron(I,I+p*r*X+(k/3)*Z)
    Wprime=W+(r*k*k/12)*(np.kron(I,2*X-r*I))
    alpha=v[0]-v[1]
    beta=R@v[2]
    actual=kron(sig(alpha),Q)+kron(sig(beta),P)
    a,b=map(np.linalg.norm,(alpha,beta))
    n=beta/b if b else np.array([1.,0.])
    u=alpha/a if a else np.array([1.,0.])
    prob=(1+a/(1-b))/2
    mix=0
    for sign,wt in [(1,prob),(-1,1-prob)]:
        pure=kron(sig(sign*u),Q)
        mixed=(pure+kron(sig(n),P))/2
        mix=mix+wt*((1-2*b)*pure+2*b*mixed)
    return (np.abs(F.sum(axis=0)-I).max(),np.abs(D-actual).max(),
            np.abs(mix-actual).max(), a+b-1, b-.5, -np.linalg.eigvalsh(W-D)[0], -np.linalg.eigvalsh(Wprime-D)[0])

if __name__=='__main__':
    N=20000
    vals=np.array([test(i) for i in range(N)])
    print('N =',N, 'seed = 9001')
    print('max errors: POVM, physical contraction, convex expression, a+b-1, b-1/2, -lambda_min(W-D), -lambda_min(Wprime-D)')
    print(vals.max(axis=0))
    for i,name in enumerate(['projective','trine','rank-one','rank-two']):
        print(name, 'min eig (W, Wprime) =',-vals[i::4,-2:].max(axis=0))
    assert vals.max()<1e-12
