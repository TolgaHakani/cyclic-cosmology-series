from e import *
from test import run
from itertools import combinations_with_replacement,islice
from scipy.optimize import linprog
from fractions import Fraction
import math
def data(z=800,m=6):
 par=b.shootN(kr=z)
 D=np.diag([1,1/np.sqrt(par[2])])
 mats=[D@run(z)@np.linalg.inv(D)]
 for l in range(2,2*m+1,2):
  R=F(0,l)[1]
  mats.append(R@b.fl(par,l,tol=2e-13)[1]@np.linalg.inv(R))
 phases=[];sig=[]
 for i,M in enumerate(mats):
  e,V=np.linalg.eig(M)
  for j in np.argsort(np.angle(e))[len(M)//2:]:
   v=V[:,j];phases.append(np.angle(e[j]))
   sig.append(np.sign((v.conj()@J[:len(v),:len(v)]@v).imag)*(-1 if i==0 else 1))
 return np.array(phases),np.array(sig)
def channels(a,s):
 w=np.r_[a,-a];m=len(a);l=(np.arange(m)+1)//2*2
 rows=[]
 for n in range(1,7):
  it=combinations_with_replacement(range(2*m),n)
  while chunk:=list(islice(it,30000)):
   x=np.array(chunk)
   mask=x[:,0]<m
   for i in range(n):
    for j in range(i):mask&=(x[:,i]-x[:,j]!=m)
   x=x[mask]
   y=2*abs(np.sin(w[x].sum(axis=1)/2))
   for xx,v in zip(x[y<.005],y[y<.005]):
    r=np.bincount(xx,minlength=2*m);r=r[:m]-r[m:]
    if r[np.flatnonzero(r)[0]]<0:continue
    if n>=5 and 2*max(l[xx%m])>sum(l[xx%m]):continue
    rows.append((v,(s*r).astype(int)))
 rows.sort(key=lambda x:x[0]);return np.array([r[0] for r in rows]),np.array([r[1] for r in rows])
def test(a,s,verbose=True):
 v,A=channels(a,s);m=len(s)
 old=np.ones(m);old[[9,10]]=2
 def lp(B,f=False):
  j=np.array([0,1,6,9,10]);return linprog(np.ones(m),A_eq=B,b_eq=np.zeros(len(B)),bounds=[(t,t) if f and i in j else (1,None) for i,t in enumerate(old)],method='highs')
 print('sig',s)
 if verbose:
  for i in range(14):print(i+1,'%.9g'%v[i],A[i],A[i]@old)
 for f in (True,False):
  lo=0;hi=len(v)+1
  while hi-lo>1:
   mid=(lo+hi)//2
   if lp(A[:mid],f).success:lo=mid
   else:hi=mid
  print(f,lo,v[lo-1:lo+1],lp(A[:lo],f).x)
  if not f and lo<len(v):
   B=A[:hi];r=linprog(np.zeros(hi),A_ub=-B.T,b_ub=np.zeros(m),A_eq=[B.sum(1)],b_eq=[1],bounds=(None,None))
   print('certificate',[(i+1,round(x,6)) for i,x in enumerate(r.x) if abs(x)>1e-6],r.x@B)
 for e in [1e-6,1e-5,5e-5,1e-4,2e-4,5e-4,1e-3]:
  B=A[v<=e];print(e,len(B),lp(B).x)
 return v,A
if __name__=='__main__':test(*data())
