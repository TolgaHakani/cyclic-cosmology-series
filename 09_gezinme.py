# indirgenmis 32 kip, uzun sure. arg: grup, h, toplam donus, cikti araligi, etiket, genlik carpani
from nfk import *
import sys
s=int(sys.argv[1]);h=float(sys.argv[2]);top=float(sys.argv[3]);ar=float(sys.argv[4]);et=sys.argv[5];kc=float(sys.argv[6]) if len(sys.argv)>6 else 1.
m=yukle();G6=int(sys.argv[7]);m=alti(m);m['g6']=(5000*m['g6']/abs(m['g6']) if G6==2 else m['g6']);v=np.load(VERI/'nf_bas.npz')['z'][s]*np.exp(-1j*m['w'])[:,None]*kc;kw=m['ka']*m['w'];sub=int(round(ar/h));rg=np.random.default_rng(3);v=np.repeat(v[:,7:8],8,1);v=v*(1+1e-6*(rg.normal(size=v.shape)+1j*rg.normal(size=v.shape)));nT=int(top/ar);n0=0.;blok=1000
E=lambda V,H:(kw[None,:,None]*abs(V)**2).sum(1)+H
I0=abs(v)**2;mx=I0.copy();mn=I0.copy();mx8=[];Es=[];ort=[];t0=time.time();v1=v.copy();ilk=None
for b_ in range(0,nT,blok):
    k_=min(blok,nT-b_);V,H=nf(m,v1,sub and ar/sub,sub,k_,n0);n0+=k_*ar;v1=V[-1].copy();I=abs(V)**2;mx=np.maximum(mx,I.max(0));mn=np.minimum(mn,I.min(0));e=E(V,H);Es.append(e[[0,-1]]);mx8.append(I[:,7].max(0));ort.append(I.mean(0))
    if ilk is None:ilk=e[0]
    np.savez(VERI/('nfuzun_%s.npz'%et),mx=mx,mn=mn,mx8=np.array(mx8),ort=np.array(ort),I0=I0,Es=np.array(Es),n=n0)
print(et,'sure %.0f'%(time.time()-t0),'donus %.1e'%n0,'enerji goreli sapma %.1e'%abs(np.array(Es)/ilk-1).max(),'|z8|^2 en buyuk/ilk',np.round(mx[7]/I0[7],4).tolist(),'son vektor',complex(v1[0,6]),flush=True)
