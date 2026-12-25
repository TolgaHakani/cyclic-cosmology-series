
# kaos esigi taramasi. arg: duzey tohum g6(0: yok, 1: kotumser 5000) donus
from nfk import *
import sys
d=float(sys.argv[1]);s=int(sys.argv[2]);g6=int(sys.argv[3]);top=float(sys.argv[4]);m=yukle()
if g6:m=alti(m);m['g6']=5000*m['g6']/abs(m['g6'])
rg=np.random.default_rng(1000*s+int(round(d*1000)));e=abs(m['w']*m['ka'])/T;EO=5.403262664499139e-06;v=np.zeros((32,8),complex);guc=np.argsort(-abs(m['g'])/abs(m['d']))[:100]
for l in range(8):
    w=np.zeros(32)
    if l<4:w=rg.exponential(size=32)          # butun kiplere yayilmis
    else:                                      # guclu bir rezonansin kipleri + bir kip
        F=abs(m['F'][rg.choice(guc)])-1;w[F]=rg.exponential(size=4);w[rg.integers(32)]+=rg.exponential()
    w[7]=0;w*=d*EO/w.sum();w[7]=2e-3*d*e[7]*EO/e[0];v[:,l]=np.sqrt(w/e)*np.exp(2j*np.pi*rg.uniform(size=32))
nr=np.linalg.norm(v,axis=0);p=(rg.normal(size=v.shape)+1j*rg.normal(size=v.shape))*abs(v);p*=1e-9*nr/np.linalg.norm(p,axis=0);a=v.copy();c=v+p;n=0.;L=np.zeros(8);I0=abs(v[7])**2;mx=I0.copy();ara=2000.;son=None;yari=None
for i in range(int(top/ara)):
    V,_=nf(m,a,20.,10,10,n);U,_=nf(m,c,20.,100,1,n);n+=ara;a=V[-1].copy();q=U[-1]-a;r=np.linalg.norm(q,axis=0);L+=np.log(r/(1e-9*nr));c=a+q*(1e-9*nr/r);mx=np.maximum(mx,(abs(V[:,7])**2).max(0))
    if abs(n-top/2)<1:yari=L.copy()
print('SONUC',d,s,g6,' '.join('%.1f'%x for x in yari),'|',' '.join('%.1f'%x for x in L),'|',' '.join('%.4f'%x for x in mx/I0),flush=True)
