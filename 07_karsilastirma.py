# indirgenmis denklem ile dogrudan yorungelerin karsilastirilmasi
from nfk import *
import sys
init();merkez();K.Q2.update(pickle.load(open(VERI/'q2_tam.pkl','rb')));m=yukle();th=K.th
from scipy.optimize import minimize_scalar as ms
def frek(z):
    n=len(z);w=np.hanning(n+2)[1:-1];t=np.arange(n);F=lambda g:abs(np.sum(w*z*np.exp(-1j*g*t)));gs=np.linspace(-.004,.004,161);i=np.argmax([F(x) for x in gs]);r=ms(lambda x:-F(x),bounds=(gs[max(i-1,0)],gs[min(i+1,160)]),method='bounded',options=dict(xatol=1e-12));return r.x,F(r.x)/w.sum()
Bas=[]
for s in(0,1):
    a=np.load(VERI/('uzun_s%d.npz'%s));Z=a['Z'].astype(complex);n=len(Z);z0=normal(Z[0].copy());Bas.append(z0)
    # surekli zaman: n=1. donus
    v0=z0*np.exp(-1j*m['w']*1)[:,None]
    for ad,mm in(('B+rezonans',m),('yalniz B',dict(m,F=m['F'][:1],d=m['d'][:1],g=m['g'][:1]*0))):
        V,H=nf(mm,v0,1.,1,n-1,1.);V=np.concatenate([v0[None],V])
        if ad[0]=='B' and s==0:print('H goreli degisim',(abs(H-H[0])/abs(H[0])).max())
        for e in range(8):
            D=Z[:,:,e]*np.exp(-1j*np.outer(np.arange(1,n+1),th));U=V[:,:,e];b_=(abs(D)**2).mean(0);bas=b_>.02*b_.max();bas[7]=False;b_=np.array([frek(D[:n//2,j])[1]**2 for j in range(32)]);bas=b_>.02*b_.max();bas[7]=False;J=np.where(bas)[0]
            f1=np.array([frek(D[:n//2,j]) for j in J]);f2=np.array([frek(D[n//2:,j]) for j in J]);g1=np.array([frek(U[:n//2,j]) for j in J]);g2=np.array([frek(U[n//2:,j]) for j in J])
            print(ad,a['ad'][e],'| frekans hatasi/kayma %.3f %.3f | genlik degisimi olculen %s model %s'%(np.linalg.norm(f1[:,0]-g1[:,0])/np.linalg.norm(f1[:,0]),np.linalg.norm(f2[:,0]-g2[:,0])/np.linalg.norm(f2[:,0]),*[' '.join('%+.1f'%(100*(y[i,1]/x[i,1]-1)) for i in np.argsort(-abs(f2[:,1]/f1[:,1]-1))[:3]) for x,y in((f1,f2),(g1,g2))]),flush=True)
np.savez(VERI/'nf_bas.npz',z=np.array(Bas))
