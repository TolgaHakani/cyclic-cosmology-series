"""Makale 96 modeli: durağan denge ve kuvvetler. / Paper 96 model: static equilibrium and forces."""
import os,sys,subprocess,csv
for k in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'): os.environ[k]='1'
from pathlib import Path
W=Path(__file__).resolve().parent
sys.path.insert(0,str(W))
subprocess.run(['g++','-std=c++17','-O3','-fPIC','-shared',str(W/'force.cpp'),'-o',str(W/'force.so')],check=True)
import numpy as np, ctypes as ct
from scipy.optimize import root,brentq
from scipy.linalg import block_diag,eig
from inner import Model
lib=ct.CDLL(str(W/'force.so')); lib.set_ep.argtypes=[ct.c_double]; lib.set_ep.restype=None
vec=np.ctypeslib.ndpointer(dtype=np.float64,flags='C_CONTIGUOUS')
lib.evaluate.argtypes=[ct.c_int,ct.c_int]+[vec]*5; lib.evaluate.restype=None
DC,LC=0.0048250384418733125,-0.002434681238039634   # Makale 96, D_C ve Lambda_C

class Flow:
    def __init__(s,ep,k=12,N=120,n=256):
        s.ep=ep;s.k=k;s.n=n; m=s.m=Model(N=N,n=n,ep=ep,count=k)
        s.data=np.array([m.w,m.W,m.A,m.D,m.K,m.L,m.Lchi,m.R,np.arccos(m.z),m.F]).T.copy()
        s.h=m.H.transpose(1,0,2).copy()
        b=s.raw(np.zeros(k),np.zeros(k)); s.u0,s.d0,s.area0=b[0],b[1],b[4]
        s.g=((m.w*m.W)@m.H[0])/(m.w@m.W); s.l=2*((m.w*m.W**2)@m.H[0])/(m.w@m.W**2)
    def raw(s,q,v):
        lib.set_ep(s.ep);k=s.k;r=np.zeros(k*k+2*k+3)
        lib.evaluate(s.n,k,s.data,s.h,np.ascontiguousarray(q,dtype=float),np.ascontiguousarray(v,dtype=float),r)
        return r[0],r[3:k+3],r[k+3:2*k+3],r[2*k+3:].reshape(k,k),r[1],r[2]
    def evaluate(s,q,v):
        U,d,g,G,a,mn=s.raw(q,v); return U-s.u0-s.d0@q,d-s.d0,g,G,a/s.area0,mn
class Ground:
    """Duragan denge ve dogrusal tayf: (ln a, Q), kinetik matris diag(-6,G)."""
    def __init__(s,f,La,D=DC,dh=8e-5):
        s.f=f;k=s.k=f.k;g=s.g=f.g;l=s.l=f.l;z=np.zeros(k)
        def st(q,det=False):
            U,d,_,G,ar,mn=f.evaluate(q,z);L=La*np.exp(q@l);r=-2*(U+L);e=d+r*g+L*l
            return (r,L,G,ar,mn,e) if det else e
        q=s.q=root(st,z,tol=1e-11,options=dict(eps=1e-12)).x
        r,L,G,ar,mn,e=st(q,True);assert abs(e).max()<1e-11 and r>0 and mn>0
        s.r,s.L,s.area=r,L,ar;s.a=D*np.exp(g@q)/r;s.kap=r/6;s.K=s.a**2*s.kap
        H=np.empty((k,k))
        for i,de in enumerate(dh*np.eye(k)):
            m2,m1,p1,p2=[f.evaluate(q+a*de,z)[1] for a in(-2,-1,1,2)];H[:,i]=(m2-8*m1+8*p1-p2)/(12*dh)
        H=(H+H.T)/2+r*np.outer(g,g)+L*np.outer(l,l)
        X=block_diag(-6.,G);V=block_diag(-r,H);V[0,1:]=V[1:,0]=-r*g
        lam,U=eig(V,X);s.lam=lam[np.argsort(lam.real)]
        s.stable=abs(lam.imag).max()<1e-10 and lam.real.min()>0
        if s.stable:
            ix=np.argsort(lam.real);U=U.real[:,ix];s.w=np.sqrt(lam.real[ix]);sg=np.diag(U.T@X@U);s.sig=np.sign(sg);U=U/np.sqrt(abs(sg))
            U[:,0]*=np.sign(U[0,0]);U[:,1]*=np.sign(U[1,1]);s.U=U;s.inv=s.sig[:,None]*(U.T@X)
            assert s.sig[0]==-1 and s.sig[1:].min()==1
    def rhs(s,t,y):
        k=s.k;b=y[0];dq=y[1:k+1];h=y[k+1];v=y[k+2:]
        U,d,c,G,ar,mn=s.f.evaluate(s.q+dq,v);J=v@G@v
        r=s.r*np.exp(s.g@dq-b);L=s.L*np.exp(s.l@dq);p=s.kap*np.exp(-2*b)
        f=np.empty_like(y);f[:k+1]=y[k+1:];f[k+1]=p-.5*J-r/6;f[k+2:]=-3*h*v-np.linalg.solve(G,d+c+r*s.g+L*s.l);return f
def coup(b,h=.002):
    """Makale 96'daki g0,g1: iA'=g0 conj(A)B, iB'=-delta B+g1 A^2"""
    z=np.zeros(b.k+1);u,v=b.U[:,:2].T
    F=lambda y:b.inv[:2]@b.rhs(0.,y)[b.k+1:]
    F0=F(np.r_[z,z])
    def pair(d):
        c=lambda t:(F(t*d)+F(-t*d)-2*F0)/(2*t*t)
        return (4*c(h/2)-c(h))/3
    def T(vel):
        e=(lambda x:np.r_[z,x]) if vel else (lambda x:np.r_[x,z])
        return pair(e(u))[1],(pair(e(u+v))-pair(e(u-v)))[0]/4
    p,q=T(False);d,e=T(True);w0,w1=b.w[:2]
    return (q+w0*w1*e)/(2*w0),(p-w0**2*d)/(4*w1)
def branch(f):
    """2:1 noktasi ve kararliligin bittigi carpisma, x=|Lambda|/lambda_0"""
    lam0=f.m.lam[0]
    d=lambda x:(lambda b:(b.w[1]-2*b.w[0])/b.w[0] if b.stable else -1.5)(Ground(f,-x*lam0))
    xr=brentq(d,.3,.55,xtol=1e-12);lo,hi=xr,.9
    for _ in range(34):
        m=(lo+hi)/2
        if Ground(f,-m*lam0).stable: lo=m
        else: hi=m
    b=Ground(f,-xr*lam0);g0,g1=coup(b)
    return dict(fark=2*f.ep,k=f.k,N=f.m.N,n=f.n,lambda0=lam0,x_rez=xr,x_carp=lo,L_rez_LC=xr*lam0/abs(LC),L_carp_LC=lo*lam0/abs(LC),w0=b.w[0],w1=b.w[1],g0=g0,g1=g1,gamma_w0=np.sqrt(-g0*g1)/b.w[0])
def write(name,rows):
    with (W/name).open('w',newline='') as fp:
        w=csv.DictWriter(fp,list(rows[0]),lineterminator='\n');w.writeheader();w.writerows(rows)
