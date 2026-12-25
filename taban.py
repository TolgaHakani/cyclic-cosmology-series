
from yol import *
import subprocess
def derle():
    for a,ek in(('jet','-Wno-psabi'),('jet2','-Wno-ignored-attributes -Wno-psabi'),('uz8','-ffp-contract=fast'),('nf8','-ffp-contract=fast')):
        if not (W/(a+'.so')).exists():subprocess.run(['g++','-std=c++17','-O3','-march=native','-mprefer-vector-width=512','-fno-math-errno','-fPIC','-shared',*ek.split(),str(W/(a+'.cpp')),'-o',str(W/(a+'.so')),'-lmvec','-lm'],check=True)
W=Path(__file__).resolve().parent;VERI=W/'veri';derle();jl=ct.CDLL(str(W/'jet.so'));k=32;NN=66
f=Flow(.2,k=32,N=150,n=384);b=setup(Ground(f,.501*LC));fl.set_ep(f.ep)
o=np.load(VERI/'yorunge.npz');y0,kap,T=o['y0'],float(o['kap']),float(o['T'])
ag=[ct.c_int,ct.c_int]+[vec]*6+[vec];jl.jrhs.argtypes=ag+[vec,vec];jl.jakis.argtypes=ag+[vec,vec,vec,ct.c_double,ct.c_int];jl.jrhs.restype=jl.jakis.restype=None
prm=(f.n,k,f.data,f.h,b.q.copy(),f.d0.copy(),f.g.copy(),f.l.copy(),np.array([f.u0,b.r,b.L,kap,f.ep]))
def paket(d):  # d:{maske:vektor(66)}, taban y0
    a=np.zeros((NN,2,8));a[:,0,0]=y0
    for m,v in d.items():a[:,0,m]=v.real;a[:,1,m]=np.imag(v)
    return a.ravel().copy()
def ac(a):a=a.reshape(NN,2,8);return a[:,0]+1j*a[:,1]
def tas(d,N=64):a=paket(d);jl.jakis(*prm,Ac,Bc,a,T,N);return ac(a)
def alan(d):a=paket(d);r=np.zeros_like(a);jl.jrhs(*prm,a,r);return ac(r)
