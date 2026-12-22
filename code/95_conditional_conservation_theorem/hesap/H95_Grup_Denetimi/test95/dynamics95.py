import numpy as np
from scipy.integrate import solve_ivp
g=np.load('groupdata.npz');z=np.load('angles14.npz');A=g['A'];sig=z['sig'];r=(A*sig).astype(int);N=abs(r).sum(1);d=g['d'];beta=z['alpha']*z['T']
k=np.load('proj16.npy')/abs(r[np.arange(16),np.argmax(abs(r)>0,axis=1)])*z['T']
w=np.array([9,4,11,8,8,7,4,4,13,13,8,4,8])
rng=np.random.default_rng(164)
# use rotating complex amplitudes, I=|z|², positive real coefficients only as sensitivity model.
pos=np.maximum(r,0);neg=np.maximum(-r,0)
entries=[]
for l in range(16):
 for target in np.flatnonzero(r[l]):
  p=pos[l].copy();n=neg[l].copy()
  if n[target]:n[target]-=1;entries.append((l,target,neg[l,target],1,p,n))
  if p[target] and not neg[l,target]:p[target]-=1;entries.append((l,target,pos[l,target],-1,n,p))
idx,tgt,mul,sign,P,Q=map(np.array,zip(*entries))
for R in [1e-10,1e-8,1e-7,1e-6]:
 scale=np.sqrt(R);factor=k*R**((N-2)/2)
 c=factor[idx]*mul*sig[tgt]
 def f(t,y):
  Y=y.reshape(-1,13);I=abs(Y)**2
  phi=np.exp(1j*d*t)
  pp=np.prod(Y[:,None,:]**P[None,:,:]*Y.conj()[:,None,:]**Q[None,:,:],axis=-1)
  pp*=c*np.where(sign==1,phi[idx],phi[idx].conj())
  v=(I@beta.T)*R*Y
  for j in range(13):v[:,j]+=pp[:,tgt==j].sum(1)
  return (1j*v).ravel()
 Y=rng.normal(size=(4,13))+1j*rng.normal(size=(4,13));Y/=np.linalg.norm(Y,axis=1)[:,None]
 for tol in [1e-9,1e-11]:
  sol=solve_ivp(f,(0,20000),Y.ravel(),rtol=tol,atol=tol*.01,method='DOP853',t_eval=np.linspace(0,20000,401))
  V=sol.y.T.reshape(-1,4,13);s=abs(V)**2;tot=s.sum(2);J=s@w
  print(R,tol,sol.success,tot.min(),tot.max(),max(abs(J/J[0]-1).ravel()),flush=True)
 # time derivative bound for total action, given cap 2R
 B=2*R;deg=abs(r);p=np.prod(np.where(deg>0,(deg/np.maximum(N[:,None],1))**(deg/2),1),axis=1)
 bound=2*sum(abs(A.sum(1))*k*p*B**(N/2))
 print('analytic',R,bound,R/bound,flush=True)
