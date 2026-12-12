import numpy as np, veri_uyumu as V
from scipy.optimize import minimize
N=V.N_DATA
from multiprocessing import Pool
def _one(a):
    x0,model,emax=a
    return minimize(V.chi2_fast,x0,args=(model,emax),method="Nelder-Mead",options=dict(maxiter=4000,maxfev=8000,xatol=1e-6,fatol=1e-6))
def fit(model, starts, emax=1.0):
    with Pool() as P: rs=P.map(_one,[(x0,model,emax) for x0 in starts])
    best=min(rs,key=lambda r:r.fun)
    return minimize(V.chi2_fast,best.x,args=(model,emax),method="Nelder-Mead",options=dict(maxiter=20000,maxfev=40000,xatol=1e-9,fatol=1e-9))
base=[0.68,0.0222,0.118]
R={}
R['lcdm']=fit('lcdm',[base])
R['cpl']=fit('cpl',[base+[a,b] for a in (-1.0,-0.8,-0.5,-0.3) for b in (-2.0,-1.0,-0.3,0.3)])
def logstarts(emax):
    return [base+[e,o,p] for e in (0.5*emax,emax*0.95) for o in (0.7,1.2,2.0,3.5,6.0,12.0) for p in (0.3,0.9,1.6,2.5)]
prof={}
for emax in (0.1,0.3,0.6,1.0,1.3):
    prof[emax]=fit('log',logstarts(emax),emax)
R['log']=prof[1.0]
k={'lcdm':3,'cpl':5,'log':6}
if __name__=='__main__': pass
print(f"N={N}")
for m in ('lcdm','cpl','log'):
    r=R[m]; c=r.fun
    om=(r.x[1]+r.x[2])/r.x[0]**2
    print(f"{m:5s} chi2={c:.3f} dchi2={c-R['lcdm'].fun:+.3f} AIC={c+2*k[m]:.3f} BIC={c+k[m]*np.log(N):.3f} h={r.x[0]:.4f} Om={om:.4f} p={np.round(r.x[3:],4)}")
print("profil (log modeli):")
for e,r in prof.items():
    ee,o,p=r.x[3:]
    print(f"eps<={e}: chi2={r.fun:.3f} eps={ee:.3f} om={o:.3f} ph={p:.3f} w0={-1+ee*np.sin(p)**2:.3f} wa={-ee*o*np.sin(2*p):.3f} h={r.x[0]:.4f}")
np.save('uyum_R.npy',{'R':{m:R[m].x for m in R},'chi':{m:R[m].fun for m in R},'prof':{e:(r.fun,r.x) for e,r in prof.items()}},allow_pickle=True)
