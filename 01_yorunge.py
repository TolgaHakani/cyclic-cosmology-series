
from yol import *
from multiprocessing import Pool
f=Flow(.2,k=32,N=150,n=384);b=setup(Ground(f,.501*LC));k=32;n1=33;fl.set_ep(f.ep);sc=b.kap;T0=22.80468053
def akis(a):
    y,kap,T,N=a;y=np.ascontiguousarray(y,dtype=float).copy();o=np.zeros(6);fl.set_ep(f.ep)
    fl.flow(f.n,k,f.data,f.h,b.q.copy(),f.d0.copy(),f.g.copy(),f.l.copy(),np.array([f.u0,b.r,b.L,kap]),Ac,Bc,np.ascontiguousarray(b.inv),b.w.copy(),y,T/N,N,1,1e9,1e9,o);return y
def G(a):
    u,A=a;x=b.U@u[:n1];kap=u[n1]*sc;y=np.r_[x,np.zeros(n1)];e=akis((y,kap,u[n1+1]/2,48))
    kk=b.kap;b.kap=kap;c=constraint(b,y);b.kap=kk
    return np.r_[b.inv@e[n1:]/b.w,c/sc,(u[b.pos]-A) if A is not None else (u[n1+1]-T0)]
if __name__=='__main__':
    p=Pool(2);u=np.zeros(n1+2);u[n1]=1;u[n1+1]=b.T;u[b.pos]=.0119
    for A in(.0119,None):
        for it in range(10):
            h=1e-6;E=np.eye(len(u));R=p.map(G,[(u+s*h*e,A) for e in E for s in(1,-1)]);F0=G((u,A));J=np.array([(R[2*i]-R[2*i+1])/(2*h) for i in range(len(u))]).T;d=np.linalg.solve(J,-F0);u=u+d
            if abs(d).max()<1e-11:break
        print(A,'T %.10f K/K* %.10f A %.10f artik %.1e it %d'%(u[n1+1],u[n1],u[b.pos],abs(G((u,A))).max(),it),flush=True)
    y0=np.r_[b.U@u[:n1],np.zeros(n1)];kap=u[n1]*sc;T=u[n1+1]
    np.savez(H/'veri'/'yorunge.npz',y0=y0,kap=kap,T=T)
    print('kapanma',abs(akis((y0,kap,T,96))-y0).max(),abs(akis((y0,kap,T,192))-y0).max())
