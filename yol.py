"""Hızlı kısıtlı yörünge tümleyicisi. / Fast constrained orbit integrator."""
import sys,time,json
from pathlib import Path
H=Path(__file__).resolve().parent
sys.path.insert(0,str(H))
from model96 import *
import scipy.integrate._ivp.dop853_coefficients as dc
so=H/'flow3.so'
if not so.exists():
    subprocess.run(['g++','-std=c++17','-O3','-march=native','-ffast-math','-fno-finite-math-only','-fopenmp-simd','-fPIC','-shared',str(H/'flow3.cpp'),'-o',str(so),'-lmvec','-lm'],check=True)
fl=ct.CDLL(str(so));fl.set_ep.argtypes=[ct.c_double];fl.set_ep.restype=None;D_=ct.c_double
fl.flow.argtypes=[ct.c_int,ct.c_int]+[vec]*11+[vec,D_,ct.c_int,ct.c_int,D_,D_,vec];fl.flow.restype=ct.c_int
Ac=np.ascontiguousarray(dc.A[:12,:12],dtype=float).copy();Bc=np.ascontiguousarray(dc.B,dtype=float).copy()
def constraint(b,y):
    k=b.k;U,d,c,G,ar,mn=b.f.evaluate(b.q+y[1:k+1],y[k+2:]);v=y[k+2:]
    return 3*(y[k+1]**2+b.kap*np.exp(-2*y[0]))-U-.5*v@G@v-b.r*np.exp(b.g@y[1:k+1]-y[0])-b.L*np.exp(b.l@y[1:k+1])
def setup(b):
    pos=1+int(np.argmax(abs(b.U[3,1:])));b.pos=pos;b.U[:,pos]*=np.sign(b.U[3,pos])
    b.inv=b.sig[:,None]*(b.U.T@block_diag(-6.,b.f.evaluate(b.q,np.zeros(b.k))[3]));b.R=b.w[pos]/b.w[0];b.T=2*np.pi/b.w[pos];return b
def form(b,xi,sl,z):
    am=np.zeros(b.k+1);an=am.copy();am[b.pos]=xi;am[0]=z*xi*b.R;an[0]=sl*np.pi
    return np.r_[b.U@(am*np.cos(an)),b.U@(-b.w*am*np.sin(an))]
def roots(b,xi,sl,zz=np.linspace(.05,6,240)):
    """Baslangic kisitinin butun z kokleri (yavas genlik/ esit agirlikli deger)"""
    c=[]
    for z in zz:
        with np.errstate(all='ignore'):c.append(constraint(b,form(b,xi,sl,z)))
    c=np.array(c);return [brentq(lambda z:constraint(b,form(b,xi,sl,z)),zz[i],zz[i+1],xtol=1e-14) for i in range(len(zz)-1) if np.isfinite(c[i]+c[i+1]) and c[i]*c[i+1]<0]
class NoStart(ValueError):pass
def initial(b,xi,sl):
    """z=1'den (xi->0) surekli gelen kok"""
    z=1.;x=0.;h=min(xi,1e-3)
    c=lambda z,x:constraint(b,form(b,x,sl,z))/x**2
    while x<xi:
        xn=min(x+h,xi);zn=z;ok=False
        for _ in range(40):
            e=1e-4;d=(c(zn+e,xn)-c(zn-e,xn))/(2*e);st=-c(zn,xn)/d
            if not np.isfinite(st):break
            zn+=st
            if abs(st)<max(1e-10,1e-14/xn**2):ok=True;break
        if ok and abs(zn-z)<.12:x,z=xn,zn;h=min(1.5*h,1e-3)
        else:
            h/=2 if x>0 else 1.3
            if h<1e-7:raise NoStart('kok dali xi=%.6g civarinda bitiyor, z=%.4f'%(x,z))
    g=lambda z:constraint(b,form(b,xi,sl,z))
    for e in(1e-9,1e-8,1e-7,1e-6,1e-5,1e-4):
        if g(z-e)*g(z+e)<0:z=brentq(g,z-e,z+e,xtol=1e-15,rtol=1e-15);break
    return form(b,xi,sl,z),z
def run(b,xi,sl,dur=1056,nt=16,sub=None,Sstop=1e9,xstop=.6):
    f=b.f;y,z=initial(b,xi,sl);y=y.copy();sub=sub or int(np.ceil(b.T/nt*b.w.max()/1.15))
    out=np.zeros(3*(dur*nt+1));fl.set_ep(f.ep)
    n=fl.flow(f.n,f.k,f.data,f.h,b.q.copy(),f.d0.copy(),f.g.copy(),f.l.copy(),np.array([f.u0,b.r,b.L,b.kap]),Ac,Bc,np.ascontiguousarray(b.inv),b.w.copy(),y,b.T/nt/sub,sub,dur*nt,Sstop,xstop,out)
    o=out.reshape(-1,3)[:n];return np.arange(n)/nt,o[:,0],o[:,1],o[:,2],z
