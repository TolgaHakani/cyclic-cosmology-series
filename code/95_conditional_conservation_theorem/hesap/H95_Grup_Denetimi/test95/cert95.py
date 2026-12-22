from net import *
import sympy as sp
g=np.load("groupdata.npz");A,B,d=(g[k] for k in ('A','B','d'))
def opt(ix):
 z=linprog(np.r_[np.zeros(13),1],A_eq=np.c_[A[ix],np.zeros(len(ix))],b_eq=np.zeros(len(ix)),A_ub=np.c_[np.eye(13),-np.ones(13)],b_ub=np.zeros(13),bounds=[(1,None)]*14,method='highs')
 return z
for r0 in [1e-10,1e-9,1e-8,1e-7,1e-6]:
 for eps in [1e-6,1e-5]:
  mn=d+r0*np.minimum(0,B.min(axis=1));mx=d+r0*np.maximum(0,B.max(axis=1))
  ix=np.where((mn<=eps)&(mx>=-eps))[0]
  z=opt(ix);print('cert',r0,eps,ix+1,z.fun)
  if eps==1e-6 and r0 in [1e-9,1e-8,1e-7]:print('w',z.x[:-1])
# choose rational weights for 1e-8 window
ix=np.array([0,1,3,8,10,12,13,15]);z=opt(ix);w=np.array([float(Fraction(t).limit_denominator(1000)) for t in z.x[:-1]])
den=math.lcm(*(Fraction(t).limit_denominator(1000).denominator for t in w))
w=np.rint(w*den).astype(int);print('integer',w,'zero',A[ix]@w,'ratio',w.max()/w.min())
# verify 16 coefficients signs and transition artificial schedule
c=np.array([-11,10,40,0,-46,4,53,36,10,0,32,0,0,-11,34,-18])
P=np.cumsum(c[:,None]*A,axis=0);start=np.maximum(0,-P.min(0))+1
print('pump',start,start+P[-1],P[-1],(start+1000*P[-1]).sum()/start.sum())
# calculate spectral 12 vs14 influence on phase/cert
