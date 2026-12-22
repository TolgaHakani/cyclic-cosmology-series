from net import *
import sympy as sp
from scipy.optimize import milp,LinearConstraint,Bounds
import itertools
z=np.load('angles14.npz');a=z['phase'];s=z['sig'];v,A=channels(a,s);A=A[:16];r=A*s
B=r@z['alpha']*z['T'];d=r@a
print('degree',abs(r).sum(1),'phase',d)
print('max diff old',max(abs(v[:16]-channels(*data())[0][:16])))
# Use dimensionless I=1e-8*y; phase in units of 1e-5.
D=d/1e-5;L=B*1e-3
def feasible(idx,cap,eps):
 m=L[idx];g=D[idx];return linprog(np.ones(13),A_ub=np.vstack((m,-m,np.ones((1,13)))),b_ub=np.r_[eps-g,eps+g,cap],bounds=(0,None),method='highs')
def minband(idx,cap):
 m=L[idx];g=D[idx];return linprog(np.r_[np.zeros(13),1],A_ub=np.vstack((np.c_[m,-np.ones(len(g))],np.c_[-m,-np.ones(len(g))],np.r_[np.ones(13),0])),b_ub=np.r_[-g,g,cap],bounds=(0,None),method='highs')
def lp(G):return linprog(np.ones(13),A_eq=A[G],b_eq=np.zeros(len(G)),bounds=(1,None),method='highs')
# maximum band-compatible count binary MILP
def maxgroup(cap,eps):
 M=abs(D)+np.max(abs(L),axis=1)*cap+eps+1
 a=np.vstack([np.c_[L,np.diag(M)],np.c_[-L,np.diag(M)],np.r_[np.ones(13),np.zeros(16)]])
 rr=milp(np.r_[np.zeros(13),-np.ones(16)],integrality=np.r_[np.zeros(13),np.ones(16)],bounds=Bounds(np.zeros(29),np.r_[np.full(13,cap),np.ones(16)]),constraints=LinearConstraint(a,-np.inf,np.r_[eps-D+M,eps+D+M,cap]),options={'time_limit':20,'mip_rel_gap':0})
 return np.where(rr.x[13:]>.5)[0],rr
for cap in [.01,.1,1,10,100]:
 print('bound',cap,minband(np.arange(16),cap).fun*1e-5)
 for eps in [.1,1]:
  ids=np.arange(16);un=np.array([i for i in ids if feasible([i],cap,eps).success],dtype=int);g,rr=maxgroup(cap,eps)
  # for union positive? even if max cardinality, other groups not verified
  print('group',cap,eps, 'union',un+1,lp(un).success,'max',g+1,rr.status,lp(g).success)
  print('witness',rr.x[:13]*1e-8)
# Direct certificate
b1=sp.zeros(13,1);b1[0]=1;b1[1]=45
sol=sp.linsolve((sp.Matrix(A.T),b1));q=next(iter(sol));q=sp.Matrix(q).subs({x:0 for x in set().union(*(y.free_symbols for y in q))});q*=sp.ilcm(*(x.q for x in q));q=np.array(q,dtype=int).ravel()
print('cert',q,q@A)
# transition example split into first 15 and channel 16; exact ratios
w=np.array([27,79,227,95,118,130,227,64,475,96,464,27,652]);wh=np.ones(13)
print('ratios',max(wh/w),max(w/wh),max(wh/w)*max(w/wh))
# channel 16 individually all ones
print('one',A[-1].sum())
np.savez('groupdata.npz',A=A,B=B,d=d)
