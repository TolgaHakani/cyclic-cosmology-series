import sys, numpy as np
sys.path.insert(0,'/home/claude/out')
import os; os.chdir('/home/claude/out')
import sn_uyumu as S
from scipy.optimize import minimize
from multiprocessing import Pool
DS=sys.argv[1]
SNO = S.SN(0.01) if DS=='pp' else S.DES(0.0)
def f(x,e): return S.chi2_tot(np.r_[x[:3],e,x[3:]],'log',SNO,2.0)
def one(a):
    x0,e=a
    return minimize(f,x0,args=(e,),method='Nelder-Mead',options=dict(maxiter=2000,maxfev=2000,xatol=1e-6,fatol=1e-6))
EPS=(0.55,0.6,0.65,0.7,0.8,0.9,1.1,1.2)
jobs=[([0.67,0.0222,0.116,o,p],e) for e in EPS for o in (0.5,0.8,1.5,3.0) for p in (0.4,1.0,2.2)]
with Pool(2) as P: rs=P.map(one,jobs)
out={}
for (x0,e),r in zip(jobs,rs):
    if e not in out or r.fun<out[e].fun: out[e]=r
res={}
for e in EPS:
    r=minimize(f,out[e].x,args=(e,),method='Nelder-Mead',options=dict(maxiter=5000,maxfev=5000,xatol=1e-8,fatol=1e-8))
    res[e]=(r.fun,np.r_[r.x[:3],e,r.x[3:]]); print(e,r.fun,r.x,flush=True)
np.save('/home/claude/hiz/prof2_%s.npy'%DS,res,allow_pickle=True)
