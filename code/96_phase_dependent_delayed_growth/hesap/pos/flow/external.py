"""Pointwise external Einstein difference on reconstructed 32-mode slices.
python3 external.py IX_DIRECTORY DENSITY_DIRECTORY. See accompanying note.
Corrected velocities, original Hdot, no change to the reduced source laws.
"""
from pathlib import Path
import sys,os,csv
for key in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):os.environ[key]='1'
sys.dont_write_bytecode=True
ix,den=[Path(x).resolve() for x in sys.argv[1:3]]
sys.path.insert(0,str(ix/'h96d_balance'))
from balance import Ground,np
from ellipsoid import geom
from scipy.special import roots_legendre
import sympy as sp
p,s,h,d,b,k=sp.symbols('p s h d b k')
K=[h+p]*3+[-p+s,-p-s];U=[d+b]*3+[-b,-b]
rhs=2*k+U[0]-sum(U)-p*(K[0]-sum(K))+K[0]*sum(K)-sum(y*y for y in K)
assert sp.simplify(rhs-2*k+2*d+4*p**2+2*s**2)==0
out=Path(__file__).resolve().parent
with (den/'density.csv').open() as f: meta={(q['run'],int(q['tau'])):q for q in csv.DictReader(f)}
with (den/'freedom.csv').open() as f: fit={(q['run'],int(q['tau'])):q for q in csv.DictReader(f)}
rows=[]
for tag,deg,n in [('k32',150,384),('k32fine',196,512)]:
 b=Ground(s=.5,k=32,N=deg,n=n);m=b.f.m;w=m.w
 Y=np.load(den/('profiles_'+tag+'.npz'))['Y'];arc=np.load(ix/'h96f_32/audit'/(tag+'.npz'))['Y24']
 z,wz=roots_legendre(n);V=np.polynomial.legendre.legvander(z,n)
 ints=np.empty((n,n));ints[:,0]=z+1;ints[:,1:]=(V[:,2:]-V[:,:-2])/(2*np.arange(1,n)+1)
 I=ints@((np.arange(n)+.5)[:,None]*V[:,:n].T*wz[None,:])
 norm=lambda u:np.sqrt(w@(u*u))
 for j,y in enumerate(arc):
  tau=j*24;src=meta[tag,tau];fitrow=fit[tag,tau]
  q=b.q+y[1:33];v=y[34:]*float(src['factor'])
  *_,J,r,L,curv,H,_=b.props(y)
  Hd=b.rhs(0.,y)[33]
  assert abs(Hd-(curv-.5*J-r/6))<1.e-15
  p,dp,_,_,_,_,dn,_,X,dX=m.H@q
  pt,dpt,_,ut,_,nt,dnt,_,_,_=m.H@v
  f=np.arccos(z)+X/m.L; df=(1+dX-X*m.Lchi/m.L**2)/m.L
  F,Jf=geom(np.cos(f),8.,.2)[4:8:3];B=F*Jf**2
  ft=(-3*dpt-dnt+(3*ut+nt)*(m.A+dp)+(ut-nt)*(m.D+dn))/(B*df)
  T=4*pt**2+.5*(ut-nt)**2+B*ft**2
  wall=6*(curv-Hd)-3*T
  other=Y[j]-wall
  A=(m.W*np.exp(p))**2;nz=-(m.A+dp)*m.L/m.R
  op=m.H[0].T*w
  mat=op-2*((op/A)@I)*(A*nz)
  base=2*op@(1/A)
  target=b.g*r+b.l*L
  old=V[:,:97]@np.array([float(fitrow['c'+str(i)]) for i in range(97)])
  def gap(wall):
   R=target-mat@(4*Y[j]-wall);D=R-base*((base@R)/(base@base))
   return np.linalg.norm(D)/np.linalg.norm(target)
  if j==0:assert max(abs(wall-r))<1.e-15
  row=dict(run=tag,tau=tau,r=r,L=L,avg_err=abs(w@wall-r),min_wall=min(wall),max_negative=max(other),
           bad_weight=w@((wall<0)|(other>0)),old_wall_rms=norm(old-wall)/r,
           gap_min=gap(wall),old_gap_min=gap(old),min_shift=max(0,-min(wall),max(other))/6,
           min_target=Y[j].min(),max_target=Y[j].max())
  rows.append(row)
  if j in [0,27,49]:print(*(f'{k}={float(a):.7g}' for k,a in row.items() if k!='run'))
 s=[e for e in rows if e['run']==tag]
 for k in ['min_wall','max_negative','old_wall_rms','gap_min','avg_err','bad_weight']:
  print(k,min(r[k] for r in s),max(r[k] for r in s))
 print('bad',sum(r['bad_weight']>0 for r in s),[r['tau'] for r in s if r['bad_weight']>0])
with (out/'external.csv').open('w') as f:
 wri=csv.DictWriter(f,fieldnames=list(rows[0]));wri.writeheader();wri.writerows(rows)

