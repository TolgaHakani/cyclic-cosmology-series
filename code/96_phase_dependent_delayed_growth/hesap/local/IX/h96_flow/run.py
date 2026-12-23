import os
os.environ['OPENBLAS_NUM_THREADS']='1'
os.environ['OMP_NUM_THREADS']='1'
from pathlib import Path
import sys,csv,ctypes as ct
import numpy as np
from scipy.integrate import solve_ivp
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'h96_inner'))
from inner import Model
F=ct.CDLL(str(here/'force.so')).evaluate
vec=np.ctypeslib.ndpointer(dtype=np.float64,flags='C_CONTIGUOUS')
F.argtypes=[ct.c_int,ct.c_int]+[vec]*5
F.restype=None
class Flow:
 def __init__(self,k,N,n):
    m=self.m=Model(N=N,n=n,count=k)
    self.data=np.array([m.w,m.W,m.A,m.D,m.K,m.L,m.Lchi,m.R,np.arccos(m.z),m.F]).T.copy()
    self.h=m.H.transpose(1,0,2).copy()
    self.n=n;self.k=k
    base=self.raw(np.zeros(k),np.zeros(k))
    self.u0=base[0];self.d0=base[1];self.area0=base[4]
    assert abs(self.u0)<1e-9 and abs(self.d0).max()<1e-8 and m.normerr<2e-7,(self.u0,self.d0,m.normerr)
    # Independent validation of derivatives and constant metric at reference.
    rng=np.random.default_rng(7955)
    for scale in [.01,.16]:
        q=scale*rng.normal(size=k)/np.sqrt(k);v=rng.normal(size=k)*.1
        U,d,g,G,area,mn=self.raw(q,v)
        ref=m.pot(m.H@q)
        dd=np.array([m.pot(m.H@(q+1e-17j*a)).imag/1e-17 for a in np.eye(k)])
        assert abs(U-ref)<1e-10 and abs(d-dd).max()<1e-9,(U-ref,d-dd)
        h=1e-5
        ga=((self.raw(q+h*v,v)[3]-self.raw(q-h*v,v)[3])@v)/(4*h)
        assert abs(ga-g).max()<1e-8
 def raw(self,q,v):
    k=self.k;r=np.zeros(k*k+2*k+3)
    F(self.n,k,self.data,self.h,np.ascontiguousarray(q),np.ascontiguousarray(v),r)
    return r[0],r[3:k+3],r[k+3:2*k+3],r[2*k+3:].reshape(k,k),r[1],r[2]
 def evaluate(self,q,v):
    U,d,g,G,area,mn=self.raw(q,v)
    return U-self.u0-self.d0@q,d-self.d0,g,G,area/self.area0,mn
 def test(self,mode,eps,expand=True,cycles=100,tol=5e-10,init='velocity',track=False):
    m=self.m;k=self.k;om=np.sqrt(m.lam);T=2*np.pi/om[mode]
    q=np.zeros(k);v=q.copy()
    if init=='velocity':v[mode]=eps*om[mode]/m.dc[mode]
    else:q[mode]=eps/m.dc[mode]
    U,d,g,G,ar,mn=self.evaluate(q,v)
    E0=U+.5*v@G@v; H0=np.sqrt(E0/3) if expand else 0.
    y=np.r_[q,v,H0,0.]
    def rhs(t,y):
        q=y[:k];v=y[k:2*k];H=y[-2]
        U,d,g,G,ar,mn=self.evaluate(q,v)
        acc=-np.linalg.solve(G,d+g)-3*H*v
        return np.concatenate((v,acc,[-.5*(v@G@v) if expand else 0.,H]))
    def area_event(t,y):return 9.-self.evaluate(y[:k],y[k:2*k])[4]
    def slope(t,y):return self.evaluate(y[:k],y[k:2*k])[5]-.1
    area_event.terminal=True;slope.terminal=True
    grid=np.linspace(0,cycles*T,cycles*32+1)
    sol=solve_ivp(rhs,[0,grid[-1]],y,method='DOP853',rtol=tol,atol=tol*1e-5,t_eval=grid,events=[area_event,slope])
    assert sol.success,sol.message
    flag='finished'
    t=sol.t;Y=sol.y.T
    for j,tp in enumerate(sol.t_events):
        if len(tp):
            flag=['area9','slope01'][j]
            t=np.r_[t,tp[0]];Y=np.vstack((Y,sol.y_events[j][0]))
    out=[]
    for tt,row in zip(t,Y):
        q=row[:k];v=row[k:k*2];H=row[-2];U,d,g,G,ar,mn=self.evaluate(q,v)
        E=U+.5*v@G@v;em=.5*(m.lam*q*q+v*v)
        other=(em.sum()-em[mode])
        out.append([tt/T,H,np.exp(row[-1]),ar,q[0],m.dc@q,E/E0,other/E0,other/em.sum(),mn,(3*H*H-E)/E0 if expand else (E-E0)/E0,np.linalg.eigvalsh(G)[0]])
    w=np.array(out)
    if track:np.savetxt(here/f'plot_{k}_{mode}_{eps}_{int(expand)}.csv',w,delimiter=',',header='time_over_T,H,a,area_ratio,Q0,linear_shape,E_over_E0,other_over_E0,other_share_quadratic,min_map_derivative,balance,min_G',comments='')
    return dict(k=k,N=m.N,n=m.n,init=init,mode=mode,eps=eps,expand=int(expand),tol=tol,cycles=cycles,end=t[-1]/T,stop=flag,H0=H0,E0=E0,peak_area=max(w[:,3]),min_area=min(w[:,3]),end_area=w[-1,3],maxQ0=max(w[:,4]),max_other=max(w[:,7]),max_share=max(w[:,8]),min_slope=min(w[:,9]),min_G=min(w[:,11]),final_a=w[-1,2],final_energy=w[-1,6],max_abs_balance=max(abs(w[:,10])),max_Erise=max(np.diff(w[:,6])),evaluations=sol.nfev)
if __name__=='__main__':
 k,N,n,cycles=map(int,sys.argv[1:5]);tol=float(sys.argv[5]);init=sys.argv[6]
 f=Flow(k,N,n);print('static errors',f.u0,abs(f.d0).max(),f.m.normerr,flush=True)
 with (here/f'results_{k}_{N}_{n}_{cycles}_{init}.csv').open('w',newline='') as fp:
    writer=None
    for mode in [1,2]:
        for eps in [.05,.01,.001]:
            for expand in [True,False]:
                row=f.test(mode,eps,expand,cycles,tol,init,track=(N==120 and k==6 and init=='velocity'))
                if not writer:writer=csv.DictWriter(fp,fieldnames=list(row));writer.writeheader()
                writer.writerow(row);fp.flush()
                print(mode,eps,expand,row['stop'],row['end'],row['peak_area'],row['max_other'],row['max_abs_balance'],flush=True)
