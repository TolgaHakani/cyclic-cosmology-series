"""Phase/parameter scan of Friedmann-constrained trajectories in the original model."""
from pathlib import Path
import sys,os,csv
where=Path(__file__).resolve().parent
sys.path.insert(0,str(where.parent/'h96d_balance'))
from balance import Ground,brentq,solve_ivp,np
def save(file,rows):
 with (where/file).open('w') as f:
  w=csv.DictWriter(f,fieldnames=list(rows[0])); w.writeheader();w.writerows(rows)
def initial(b,eps,phase,seed=0,angle=0,slowphase=0):
 # phase in units of pi. The third (index 1) mode can be seeded independently.
 m=b.pos;w=b.w
 if b.U[1,1]<0:
  b.U[:,1]*=-1;b.inv[1]*=-1
 def form(z):
  am=np.zeros(len(w));ang=am.copy()
  am[m]=eps;am[1]=seed*eps*w[m]/w[1];am[0]=z*eps*b.R*np.hypot(1.,seed)
  ang[m]=phase*np.pi;ang[1]=angle*np.pi;ang[0]=slowphase*np.pi
  return np.r_[b.U@(am*np.cos(ang)),b.U@(-w*am*np.sin(ang))]
 z=brentq(lambda z:b.constraint(form(z)),.60,1.45,xtol=1e-14)
 return form(z),z
def den(b,Y):
 x=Y[:,:b.k+1];v=Y[:,b.k+1:]
 P=x@b.inv.T;V=v@b.inv.T
 E=P**2*b.w**2+V**2;S=E.sum(axis=1)
 Z=P-1j*V/b.w;phi=np.angle(Z[:,1]*Z[:,0].conj()**2)
 return np.linalg.norm(x,axis=1),np.linalg.norm(v,axis=1),np.sqrt(S),E/S[:,None],phi
def run(label,s=.5,k=6,eps=.004,phase=0.,dur=1056,tol=2e-9,nt=16,seed=0.,angle=0.,sl=0.,limit=.30,N=120,n=256):
 b=Ground(s=s,k=k,N=N,n=n)
 h=k+1;tau=b.T
 y,z=initial(b,eps,phase,seed,angle,sl)
 def stop(t,y):return np.linalg.norm(y[:h])-limit
 stop.terminal=True;stop.direction=1
 def event(t,y):return np.linalg.norm(y[:h])-.25
 a=solve_ivp(b.rhs,[0,tau*dur],y,rtol=tol,atol=eps*tol*.001,method='DOP853',events=[stop,event],t_eval=np.linspace(0,tau*dur,nt*dur+1))
 assert a.success
 Y=a.y.T;t=a.t/tau
 if a.status==1:
  Y=np.vstack([Y,a.y_events[0][0]]);t=np.r_[t,a.t_events[0][0]/tau]
 r,v,S,E,phi=den(b,Y)
 Q=S/S[0];isamp=Q.argmax()
 ix=np.unique(np.r_[np.arange(0,len(Y),nt),len(Y)-1,isamp,r.argmax()])
 c=max(abs(b.constraint(Y[i])) for i in ix)/(3*b.kap)
 out=dict(name=label,k=k,s=s,K=b.K,eps=eps,phase=phase,seed=seed,angle=angle,sl=sl,z=z,tol=tol,nt=nt,T=tau,
  w0=b.w[0],w1=b.w[1],wp=b.w[b.pos],delta=b.w[1]-2*b.w[0],S0=S[0],R0=r[0],end=t[-1],stop=a.status,
  rmax=r.max(),smax=Q.max(),tpeak=t[isamp],sfinal=Q[-1],rfinal=r[-1],
  lowmax=E[:,1].max(),othermax=(1-E[:,[0,1,b.pos]].sum(axis=1)).max(),
  first=a.t_events[1][0]/tau if len(a.t_events[1]) else '',cross=len(a.t_events[1]),C=c)
 print(label,s,k,phase,sl,seed,angle,'end',round(t[-1],3),'smax',round(Q.max(),6),'rmax',round(r.max(),6),'cross',out['cross'],flush=True)
 outdir=where/'results';outdir.mkdir(exist_ok=True)
 save('results/'+label+'.csv',[out])
 np.savez_compressed(outdir/(label+'.npz'),t=t,Y=Y,events=a.t_events[1]/tau,states=a.y_events[1])
 return out
if __name__=='__main__':
 import json
 run(**json.loads(sys.argv[1]))
