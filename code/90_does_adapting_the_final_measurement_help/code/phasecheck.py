"""Direct check of the phase map and the adaptive branch bounds."""
import numpy as np
from numpy import kron as K
from scipy.linalg import fractional_matrix_power
rng=np.random.default_rng(9089)
I=np.eye(2)
X=np.array([[0,1],[1,0]])
Y=np.array([[0,-1j],[1j,0]])
Z=np.diag([1,-1])
H=(X+Z)/np.sqrt(2)
U=np.diag([1,1j])@H
R=np.eye(4)[:,[0,3,1,2]]@np.diag([1,1,1,-1])@K(I,H)
V=np.eye(4)[:,[1,2]]
def N(z):return z.real*Z+z.imag*X
def effects():
    n=(rng.normal(size=(3,2,2))+1j*rng.normal(size=(3,2,2)))
    n=n.conj().transpose(0,2,1)@n
    E=fractional_matrix_power(n.sum(axis=0),-0.5)
    return E@n@E
# direct contraction: trace physical fourth qubit
def phi(D,F):
    B=K(I,V@U.conj().T)@D@K(I,U@V.T)
    a=np.trace((K(np.eye(4),F)@B).reshape(4,2,4,2),axis1=1,axis2=3)
    return K(I,U)@a@K(I,U.conj().T)
err=0.0; mineig=10
for _ in range(3000):
    p=2/3
    r=rng.random(); k=np.sqrt(1-r*r); t=p*k; th=2*np.pi*rng.random()
    G=p*I+r*X
    Q=G+t*Z; P=G-t*Z
    A=K(r*I+p*Z,Z)+K(t*X,X)
    h=np.cos(th)*(K(r*I+p*Z,Z)-K(t*X,X))+np.sin(th)*(K(r*I+p*Z,X)+K(t*X,Z))
    Fs=effects()
    fk,fr,fy=Fs[:,0,1]
    D=R.T@(phi(A,Fs[0])+phi(-A,Fs[1])+phi(h,Fs[2]))@R
    pred=K(N((fk-fr).conjugate()),Q)+K(N(np.exp(1j*th)*fy.conjugate()),P)
    W=K(I,I+2*r/3*X+k/3*Z)
    err=max(err,np.max(np.abs(pred-D)))
    mineig=min(mineig,np.linalg.eigvalsh(W-D)[0])
print("maximum absolute phase map error:",err)
print("minimum slack eigenvalue:",mineig)
assert err<1e-12 and mineig>-1e-12
