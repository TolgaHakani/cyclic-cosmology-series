from evolve import np,sys,World,rk4,dump,Path,time
def measure(W,y):
 n=W.n
 q=y[:-5].reshape(7,n)
 p,s,f,vp,vs,vf,Y=q
 pi,si,fi,_,_,_,Yi=W.reference[:-5].reshape(7,n)
 p0=pi.copy();s0=si.copy();f0=fi.copy()
 return dict(profile_change=np.sqrt(W.w@(4*(p-p0)**2+2*(s-s0)**2+(f-f0)**2)),
             sigma_change=np.sqrt(W.w@((s-s0)**2)),
             Yshift=np.sqrt(W.w@((Y-Yi)**2)))
if __name__=='__main__':
 n,lam,tag,h,skip=sys.argv[1:6]
 n=int(n);W=World(n,float(lam));step=float(h)
 W.reference=W.v0.copy()
 W.v0=np.load('out/'+tag+'.npz')['last']
 rows=[];now=time.monotonic();previous=None
 for r,y in rk4(W,220.,step,int(skip)):
  r.update(measure(W,y));r['t']+=120.;r['tau']=r['t']/W.period
  if previous is not None and previous['H']*r['H']<0:
   t=previous['t']-previous['H']*(r['t']-previous['t'])/(r['H']-previous['H'])
   print('turn',t,r['bratio'],r['profile_change'],r['T'],flush=True)
  rows.append(r);previous=r
  if len(rows)%100==1:print(tag,r['t'],r['bratio'],r['H'],r['Hconstraint'],r['Mconstraint'],r['balance'],time.monotonic()-now,flush=True)
 dump('out/more_'+tag+'.csv',rows);np.savez_compressed('out/more_'+tag+'.npz',last=y)

