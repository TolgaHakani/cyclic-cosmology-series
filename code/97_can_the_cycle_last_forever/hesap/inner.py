"""H96. Static Einstein-sigma ellipsoid. Use a single BLAS thread."""
import os
for name in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[name]="1"
import numpy as np
from scipy.special import roots_legendre, ellipk, ellipe
from scipy.linalg import eig
from ellipsoid import geom,basis,mats
from pathlib import Path

out=Path(__file__).resolve().parent
def modes(N,c,ep):
    z,w=roots_legendre(3*N+12);z=z[:,None]
    X,Y,P,S=mats(z,N,c,ep)
    M=P[:,:N+1].T*w;Q=S[:,N+1:].T*w
    A=M@X;B=M@P;C=Q@Y;D=Q@S
    l,U=eig(np.vstack((A,C)),np.vstack((B,D)))
    idx=l.real.argsort()
    return l[idx],U[:,idx]

def profile(z,N,c,ep,U):
    W,A,D,K,F,Fp,V,L,Lchi=geom(z,c,ep)
    p,p1,p2,s,s1,s2=[a@U for a in basis(z,N)]
    p2=p2/L**2-p1*Lchi/L**3;s2=s2/L**2-s1*Lchi/L**3
    p1=p1/L;s1=s1/L
    u=-p+s;u1=-p1+s1;v=-p-s;v1=-p1-s1;v2=-p2-s2
    xi=(-2*p1+s1-4*A*p+2*(A+D)*s)/F
    Ap=A*(D-A);Dp=-K-D*D
    xp=(-2*p2+s2-4*Ap*p-4*A*p1+2*(Ap+Dp)*s+2*(A+D)*s1-Fp*xi)/F
    return np.array([p,p1,p2,u,u1,v,v1,v2,xi,xp])
class Model:
 def __init__(self,N=110,n=500,c=8.,ep=.2,count=3):
    self.N=N;self.c=c;self.ep=ep;self.n=n;self.count=count
    l,U=modes(N,c,ep)
    assert abs(l[:count].imag).max()<1e-10
    self.lam=l[:count].real
    z,w=roots_legendre(n)
    self.z=z;self.R=np.sqrt(1-z*z)
    self.W,self.A,self.D,self.K,self.F,self.Fp,self.V,self.L,self.Lchi=geom(z,c,ep)
    g=self.L*self.W**2*w
    self.w=g/g.sum()
    U=U[:,:count].real
    H=profile(z[:,None],N,c,ep,U)
    p,_,_,u,_,v,_,_,xi,_=H
    G=4*p.T@(self.w[:,None]*p)+.5*(u-v).T@(self.w[:,None]*(u-v))+xi.T@((self.w*self.F)[:,None]*xi)
    scale=1/np.sqrt(np.diag(G))
    self.normerr=abs(scale[:,None]*G*scale-np.eye(count)).max()
    U*=scale;H*=scale
    dA=(w*self.L)@(u+v)/np.dot(w,self.L)
    m,ww=roots_legendre(470)
    z1=np.cos((m+1)*np.pi/2)
    L1=geom(z1,c,ep)[7]
    u1=profile(z1[:,None],N,c,ep,U)[3]
    vec=(ww*L1)@u1/(ww@L1)
    eq=profile(np.array([[0.]]),N,c,ep,U)[5,0,:]
    z2=np.cos((m+1)*np.pi/2);sm=np.sqrt(1-z2*z2)
    p2,_,_,u2,_,v2,vp,_,_,_=profile(z2[:,None],N,c,ep,U)
    # axis ratio of the re-embedded surface. Derivative of height:
    # dz/dchi=sqrt(L^2 e^2u - (R' e^v+R e^v v')^2); base c sin chi
    dheight=(ww*np.pi/2/(2*c*c*sm))@((L1**2)[:,None]*u2-z2[:,None]*(z2[:,None]*v2+(sm*L1)[:,None]*vp))
    signs=np.sign(dheight-eq)
    signs[0]=np.sign(dA[0])
    self.H=H*signs
    self.U=U*signs
    self.dA=dA*signs;self.dheight=dheight*signs;self.deq=eq*signs
    self.dratio=(dheight-eq)*signs
    self.meridian=(vec-eq)*signs
    m=1-1/self.c**2
    self.dc=self.meridian*m/(1-ellipk(m)/ellipe(m)/self.c**2)
 def pot(self,H):
    p,p1,p2,u,u1,v,v1,v2,xi,xp=H
    # target polar angle f=chi+xi/L. df/dell=(1+xp-xi*Lchi/L**2)/L
    f=np.arccos(self.z)+xi/self.L
    W,A,D,K,F,Fp,V,L,Lchi=geom(np.cos(f),self.c,self.ep)
    a=self.A+p1
    ap=self.A*(self.D-self.A)+p2
    b,cc=u1,self.D+v1
    Cpp_over_C=-self.K+2*self.D*v1+v1*v1+v2
    halfR=np.exp(-2*u)*(-Cpp_over_C+b*cc-4*(ap+(cc-b)*a)-10*a*a)
    dx=(L/self.L)*(1+xp-xi*self.Lchi/self.L**2)
    sigma=F/2*(np.exp(-2*u)*dx**2+np.exp(-2*v)*(np.sin(f)/self.R)**2)+V
    return self.w@(self.W**2*np.exp(2*p)*(sigma-halfR))
 def vertices(self,rad=.012,steps=16):
    C=self.count
    def coeff(v):
        f=self.H@v
        values=np.array([self.pot(f*zz) for zz in rad*np.exp(2j*np.pi*np.arange(steps)/steps)])
        return np.fft.fft(values).real[:4]/steps/rad**np.arange(4)
    eye=np.eye(C)
    u=np.array([coeff(e) for e in eye])
    T=np.zeros([C,C,C]);Z=np.empty((C,C))
    for i in range(C):
        T[i,i,i]=6*u[i,3];Z[i,i]=2*u[i,2]
        for j in range(i+1,C):
            cp,cm=coeff(eye[i]+eye[j]),coeff(eye[i]-eye[j])
            Z[i,j]=Z[j,i]=.5*(cp[2]-cm[2])
            T[i,i,j]=T[i,j,i]=T[j,i,i]=cp[3]-cm[3]-2*u[j,3]
            T[j,j,i]=T[j,i,j]=T[i,j,j]=cp[3]+cm[3]-2*u[i,3]
            for k in range(j+1,C):
                pair=cp[3]
                z=coeff(eye[i]+eye[j]+eye[k])[3]-pair-coeff(eye[i]+eye[k])[3]-coeff(eye[k]+eye[j])[3]+u[i,3]+u[j,3]+u[k,3]
                T[i,j,k]=T[i,k,j]=T[j,i,k]=T[j,k,i]=T[k,i,j]=T[k,j,i]=z
    self.quaderr=abs(Z-np.diag(self.lam)).max()
    self.linearerr=abs(u[:,:2]).max()
    X=self.H[8]
    self.metric=np.einsum('p,pi,pj,pk->ijk',self.w*(self.Fp+2*self.F*self.Lchi/self.L**2),X,X,X)
    self.raw=T
    self.cubic=T-.5*self.metric*(self.lam[:,None,None]+self.lam[None,:,None]+self.lam[None,None,:])
    return self.cubic
 def save(self,name):
    np.savez(out/name,lam=self.lam,dc=self.dc,dA=self.dA,dratio=self.dratio,meridian=self.meridian,metric=self.metric,raw=self.raw,cubic=self.cubic,U=self.U,N=self.N,c=self.c,ep=self.ep)
if __name__=='__main__':
 np.set_printoptions(precision=12)
 for N,n in [(80,480),(110,600),(140,720),(160,850)]:
    m=Model(N=N,n=n)
    print(N,'lam',m.lam,'dlnceff',m.dc,'dlnA',m.dA,'dlnheight-eq',m.dratio,'dlnMeridian-eq',m.meridian,'dlnEq',m.deq,'Gerr',m.normerr,flush=True)
    C=m.vertices()
    print('linear err',m.linearerr,'quad err',m.quaderr,'cubic',C,flush=True)
    if N==160:m.save('inner.npz')
