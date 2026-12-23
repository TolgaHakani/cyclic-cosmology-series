"""Closed homogeneous 4D extension to the reduced internal-mode model.
The wall term and negative vacuum term are extra sources, absent in the flat branch.
Use tau=omega_j*t, x=Q/A, z=dQ/dt/(A omega_j), b=ln a and h=omega_j H/mu.
"""
import os,sys
from pathlib import Path
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'h96_flow'))
from run import np,Flow,solve_ivp,csv
from scipy.optimize import root
pi=np.pi
class Closed:
 def __init__(self,f,j,e,kr=800,coupled=1,tol=2e-11):
    self.f=f;self.k=k=f.k; self.j=j; self.e=e; self.kr=kr; self.coupled=coupled;self.tol=tol
    m=f.m
    self.A=e/m.dc[j];self.om=np.sqrt(m.lam[j]);self.bm=self.A**2/6;self.mu=self.bm*m.lam[j];self.K=self.mu*kr
    self.g=coupled*((m.w*m.W)@m.H[0])/(m.w@m.W)
    self.l=2*coupled*((m.w*m.W**2)@m.H[0])/(m.w@m.W**2)
    self.other=np.delete(np.arange(k),j)
    self.z0=np.zeros(k)
 def initial(self,params):
    x=np.ones(self.k);x[self.other]=params[:-2]
    q=x*self.A
    self.L=-3*self.kr+6+params[-2]
    self.D=3*self.kr-self.f.evaluate(q,self.z0)[0]/self.mu-self.L*np.exp(self.l@q)
    self.D*=np.exp(-self.g@q)
    return np.r_[x,self.z0,0.,0.],2*pi*params[-1]
 def props(self,y):
    k=self.k;q=y[:k]*self.A;v=y[k:2*k]*self.A*self.om;b,h=y[2*k:2*k+2]
    U,d,c,G,ar,mn=self.f.evaluate(q,v)
    r=self.D*np.exp(self.g@q-b);L=self.L*np.exp(self.l@q);p=self.kr*np.exp(-2*b)
    kin=(v@G@v)/self.mu;U=U/self.mu;E=U+kin/2
    return q,v,b,h,r,L,p,kin,E,d,c,G,ar,mn
 def rhs(self,tau,y):
    q,v,b,h,r,L,p,kin,E,d,c,G,ar,mn=self.props(y)
    z=y[self.k:2*self.k];w=self.bm*h
    acc=-np.linalg.solve(G,(d+c+self.mu*(self.g*r+self.l*L)))/(self.om**2*self.A)-3*w*z
    vals=np.concatenate((z,acc,[w,p-r/6-kin/2]))
    if len(y)==2*self.k+2:return vals
    # Work terms in units of mu. E' = -3 b' vGv/mu - (r g + L l) . Q'
    grav=-3*w*kin;src=-(r*self.g+L*self.l)@(v/self.om)
    return np.r_[vals,min(grav,0.),max(grav,0.),src]
 def evolve(self,y,T,tol=None,**kwargs):
    tol=tol or self.tol
    sol=solve_ivp(self.rhs,[0,T],y,method='DOP853',rtol=tol,atol=tol*.012,**kwargs)
    if not sol.success:raise ArithmeticError(sol.message)
    return sol
 def shoot(self,p0=None):
    def obj(pars):
        y0,T=self.initial(pars)
        end=self.evolve(y0,T/2).y[:,-1]
        return np.r_[end[self.k:2*self.k],end[-1]]
    if p0 is None:p0=np.r_[np.zeros(self.k),1.]
    fit=root(obj,p0,tol=2.e-10,options={'eps':1.e-10,'factor':0.8})
    self.fit_err=max(abs(obj(fit.x)))
    if self.fit_err>2e-7 or fit.x[-1]<.85 or fit.x[-1]>1.15:raise ValueError((self.fit_err,fit.x))
    self.par=fit.x;self.y,self.T=self.initial(fit.x)
    return fit.x
 def diagnose(self,keep=False):
    y=self.y; T=self.T
    nt=801
    # Integrate an independently solved full trajectory, including signed work.
    so=self.evolve(np.r_[y,0.,0.,0.],T,tol=self.tol*.25,t_eval=np.linspace(0,T,nt))
    a=[];work=[]; units=self.bm
    for t,r in zip(so.t,so.y.T):
        q,v,b,h,c,L,p,kin,E,d,ga,G,ar,mn=self.props(r)
        balance=3*(units*h*h+p)-E-c-L
        a.append([t/self.T,np.exp(b),units*h*self.om,ar,mn,E,c,L,kin,r[-3],r[-2],r[-1],balance,*q,*v])
    a=np.array(a); z=a[-1];z0=a[0];E0=z0[5];ret=max(abs(so.y[:-3,-1]-y))
    if keep:
        head='phase,a,H,area,min_map,E_mu,rho_mu,vac_mu,vGv_mu,Wexp_mu,Wcon_mu,Wsrc_mu,F_mu,'+','.join('Q'+str(i) for i in range(self.k))+','+','.join('v'+str(i) for i in range(self.k))
        np.savetxt(here/('orbit_'+self.label()+'.csv'),a,delimiter=',',header=head,comments='')
    R=dict(k=self.k,N=self.f.m.N,n=self.f.m.n,j=self.j,eps=self.e,kr=self.kr,coupled=self.coupled,tol=self.tol,
           T=self.T/self.om,mu=self.mu,K=self.K,L=self.L*self.mu,D=self.D*self.mu,A=self.A,
           E0=E0*self.mu,q0=' '.join('%.16g'%x for x in z0[13:13+self.k]),area_min=min(a[:,3]),area_max=max(a[:,3]),a_min=min(a[:,1]),a_max=max(a[:,1]),
           Hmin=min(a[:,2]),Hmax=max(a[:,2]),sign_changes=sum(np.diff(np.sign(a[1:-1,2]))!=0),
           Wexp=z[9]/E0,Wcon=z[10]/E0,Wsrc=z[11]/E0,Wtotal=sum(z[9:12])/E0,dE=(z[5]-E0)/E0,
           work_error=max(abs(a[:,5]-E0-a[:,9:12].sum(axis=1)))/E0,F=max(abs(a[:,12]))/E0,ret=ret,fiterr=self.fit_err,min_map=min(a[:,4]))
    return R
 def label(self):
    return f'{self.k}_{self.j}_{self.e}_{self.kr}_{self.coupled}'
