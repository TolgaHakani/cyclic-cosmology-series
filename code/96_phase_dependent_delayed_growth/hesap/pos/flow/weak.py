"""Virtual sigma equation at a time-symmetric slice from IX.
python3 weak.py IX_FOLDER. Requires built force.so in IX. Output relative to script.
Additional stresses have no direct sigma source in this diagnostic.
"""
from pathlib import Path
import sys,os,csv
for key in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):os.environ[key]='1'
sys.dont_write_bytecode=True
ix=Path(sys.argv[1]).resolve()
sys.path.insert(0,str(ix/'h96d_balance'))
from balance import Ground,np
from inner import Model
from ellipsoid import geom
out=Path(__file__).resolve().parent
def sources(m,Q):
 z=m.z; R=m.R; J=m.L
 p,dp,_,u,_,nu,dnu,_,X,dX=m.H@Q
 f=np.arccos(z)+X/J
 df=(1+dX-X*m.Lchi/J**2)/J
 c=np.cos(f);s=np.sin(f)
 _,_,_,_,F,Fp,V,Jf,_=geom(c,8.,.2)
 B=F*Jf**2;Bf=Fp*Jf**3+126*F*s*c
 # V_f from V=-4 A D-6 A^2. Prime on target fields is target arc length.
 _,Af,Df,K,*_=geom(c,8.,.2)
 Vf=(4*Af*K+4*Af**2*Df-12*Af**2*(Df-Af))*Jf
 N2=m.W**2*np.exp(2*p)
 assert min(df)>.05
 local=N2*(.5*np.exp(-2*u)*Bf*df**2+.5*np.exp(-2*nu)*(Fp*Jf*s*s+2*F*s*c)/R**2+Vf)
 flux=N2*np.exp(-2*u)*B*df
 ph=m.H;alpha=m.A+dp;D=m.D+dnu
 M=-3*ph[1]-ph[6]+(3*ph[3]+ph[5])*alpha[:,None]+(ph[3]-ph[5])*D[:,None]
 return local,flux,M/df[:,None],B[:,None]*ph[8]/J[:,None],df
def test(m,Q,L):
 z=m.z;R=m.R;J=m.L
 P=np.polynomial.legendre.legvander(z,L-1)
 # test functions R P_l and their arc-length derivatives
 k=np.arange(L);D=(z[:,None]*P*(1+k)-k*np.roll(P,1,axis=1))/J[:,None]
 T=R[:,None]*P
 _,A=np.linalg.qr(np.sqrt(m.w)[:,None]*T)
 ph=T@np.linalg.inv(A);dp=D@np.linalg.inv(A)
 assert np.max(abs((ph.T*m.w)@ph-np.eye(L)))<1e-11
 x,y,M,S,g=sources(m,Q);u,v,_,_,_=sources(m,np.zeros_like(Q))
 force=-(ph.T@(m.w*x)+dp.T@(m.w*y))
 zero=-(ph.T@(m.w*u)+dp.T@(m.w*v))
 # Independent amplitude check by complex step, virtual perturbations of sigma only
 p,_,_,U,_,nu,_,_,X,dX=m.H@Q
 f=np.arccos(z)+X/J
 def val(g,h):
  _,_,_,_,F,_,V,Jf,_=geom(np.cos(g),8.,.2)
  return m.w@(m.W**2*np.exp(2*p)*(.5*F*(np.exp(-2*U)*(Jf*h)**2+np.exp(-2*nu)*(np.sin(g)/R)**2)+V))
 check=max(abs(val(f+1.e-20j*ph[:,i],g+1.e-20j*dp[:,i]).imag/1.e-20+force[i]) for i in (0,1,6,19,33,L-1))
 return force,(ph.T*m.w)@M,(ph.T*m.w)@S,np.linalg.norm(zero),check
norm=np.linalg.norm
if __name__=="__main__":
 rows=[]
 for tag,degree,n in [('k32',150,384),('k32fine',196,512)]:
  b=Ground(s=.5,k=32,N=degree,n=n)
  y=np.load(ix/'h96f_32/audit'/(tag+'.npz'))['Y24'][0]; assert max(abs(y[33:]))==0
  q=b.q+y[1:33];ac=b.rhs(0.,y)[34:]
  m=Model(N=degree,n=n,count=96)
  assert abs(m.H[:,:,:32]-b.f.m.H).max()<1e-10
  for L in [64,128,160,192]:
   F,A,S,zero,check=test(m,np.pad(q,(0,64)),L)
   val=norm(F)
   for k in [32,64,96]:
    if k>=L:continue
    Aj=A[:,:k]; a,_,rank,s=np.linalg.lstsq(Aj,F,rcond=1.e-12); res=F-Aj@a
    x=np.pad(ac,(0,k-32));delta=norm(x-a)/norm(ac)
    rows.append(dict(tag=tag,L=L,modes=k,force=val,zero=zero,complex_error=check,
     fixed_rel=norm(F-A[:,:32]@ac)/val,old_rel=norm(F-S[:,:32]@ac)/val,fit_rel=norm(res)/val,
     residual=norm(res),rank=rank,cond=s[0]/s[-1],correction_rel=delta,perp=norm(Aj.T@res)))
    if L==192:print(*(f'{key}={float(v):.6g}'for key,v in rows[-1].items() if key!='tag'))
 with (out/'weak.csv').open('w') as f:
  w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
 
