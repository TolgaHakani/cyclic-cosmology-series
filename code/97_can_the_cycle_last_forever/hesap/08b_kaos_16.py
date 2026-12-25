
# kaos sinamasi: cok yakin iki baslangicin ayrilmasi
from nfk import *
import sys
s=int(sys.argv[1]);kc=float(sys.argv[2]);top=float(sys.argv[3]);m=yukle();rg=np.random.default_rng(5);v=np.load(VERI/'nf_bas.npz')['z'][s]*np.exp(-1j*m['w'])[:,None]*kc
nr=np.linalg.norm(v,axis=0);p=(rg.normal(size=v.shape)+1j*rg.normal(size=v.shape))*abs(v);p*=1e-9*nr/np.linalg.norm(p,axis=0);a=v.copy();c=v+p;n=0.;L=np.zeros(8);ad=100;adim=1000.;kay=[]
for i in range(int(top/adim)):
    V,_=nf(m,a,10.,100,1,n);U,_=nf(m,c,10.,100,1,n);n+=adim;a=V[-1].copy();d=U[-1]-a;r=np.linalg.norm(d,axis=0);L+=np.log(r/(1e-9*nr));c=a+d*(1e-9*nr/r)
    if n in(1e5,2e5,5e5,1e6,2e6):kay.append(L/n);print('kaos',s,kc,'n=%.0e'%n,'lambda*n',np.round(L,1).tolist(),'lambda',[float('%.1e'%x) for x in L/n],flush=True)
