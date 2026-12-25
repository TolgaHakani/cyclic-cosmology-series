# dogrudan 32 kipli yorungeler; Pool yok, surec basina 8 baslangic
import tas8 as Q,sys
from tas8 import *
j3=ct.CDLL(str(W/'uz8.so'));j3.uzun.argtypes=ag+[vec]*5+[ct.c_double,ct.c_int,ct.c_int,vec];j3.uzun.restype=ct.c_int
def kisit(y):
    kk=b.kap;b.kap=kap;c=constraint(b,y);b.kap=kk;return c
def basla(z):   # z: {kip:karmasik}
    d=sum(2*(v*K.X[j-1]).real for j,v in z.items());f0=K.f0;C=K.C1-f0*(f0@K.C1)/(f0@f0);d=d-f0*(f0@d)/(f0@f0);y=y0+d
    for _ in range(8):y=y-C*kisit(y)/(C@C)
    return y
EO=5.403262664499139e-06
def liste(s):   # duzeyler: ic kip enerjisi / yorunge kipi enerjisi
    rg=np.random.default_rng(97+s);o=[];ph=lambda:np.exp(2j*np.pi*rg.uniform());wf=K.th-P2*np.load(VERI/'fiz.npz')['n'];e=abs(wf*K.ka/T);hz=[j for j in range(1,33) if j!=8]
    z8=lambda d:np.sqrt(2e-3*d*EO/e[0]*1.)*ph()
    if s==0:
        for d in(.005,.02,.05,.05,.1,.1,.2,.4):
            w=rg.exponential(size=31);w*=d*EO/w.sum();z={j:np.sqrt(w[i]/e[j-1])*ph() for i,j in enumerate(hz)};z[8]=z8(d);o.append(('rastgele %g'%d,z))
    else:
        for ad,ks in(('10,13,15,29',(10,13,15,29)),('7,9,16',(7,9,16)),('guclu yedi',(1,5,20,25,21,24,17)),('15,18,28,29,30',(15,18,28,29,30))):
            for d in(.05,.2):
                z={j:np.sqrt(d*EO/len(ks)/e[j-1])*ph() for j in ks};z[8]=z8(d);o.append((ad+' %g'%d,z))
    return o
if __name__=='__main__':
    s=int(sys.argv[1]);Nr=int(sys.argv[2]);NS_=int(sys.argv[3]);blok=int(sys.argv[4]);et=sys.argv[5]
    init();merkez();f0=K.f0;L=liste(s);Yb=np.array([basla(z) for _,z in L]);y=np.ascontiguousarray(Yb.T).ravel().copy();print([a for a,_ in L],'kisit',[float('%.0e'%abs(kisit(q))) for q in Yb],flush=True)
    Z=[];S_=[];t0=time.time();n=0
    while n<Nr:
        out=np.empty(blok*NN*8);j3.uzun(*prm,Ac,Bc,y,y0.copy(),f0.copy(),T,NS_,blok,out);o=out.reshape(blok,NN,8)-y0[None,:,None]
        Z.append(np.einsum('ji,nie->nje',K.Y,o).astype(np.complex64));S_.append(o[:,0,:].astype(np.float32));n+=blok
        if n%(blok*10)==0 or n>=Nr:
            np.savez(VERI/('uzun_%s.npz'%et),Z=np.concatenate(Z),S=np.concatenate(S_),ad=[a for a,_ in L]);c=[kisit(q) for q in y.reshape(NN,8).T];I=abs(Z[-1][:,7])**2
            print(n,round(time.time()-t0),'kisit %.1e'%max(map(abs,c)),'|z8|^2 blok ort',I.mean(0).round(9).tolist(),'olcek en buyuk',[float('%.3g'%v) for v in abs(np.concatenate(S_)).max(0)],flush=True)
