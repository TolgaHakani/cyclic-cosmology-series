
# acilarin adim yakinsamasi ve bagimsiz tersinme/simplektiklik denetimi
import tas8 as Q
from tas8 import *
Q.jj=ct.CDLL(str(W/'jet2.so'))
for q in(1,2,3,4,5):
    F_=getattr(Q.jj,'akis%d'%q);F_.argtypes=ag+[vec,vec,vec,vec,ct.c_double,ct.c_int];F_.restype=None
def is_(a):
    N,g=a;I=np.eye(NN);R=Q.tas8(2,[{1:I[j]+0j,2:I[min(j+1,NN-1)]+0j} for j in g],N=N);return [(j+i,r[:,1+i].real) for j,r in zip(g,R) for i in(0,1) if j+i<NN],abs(R[0][:,0]-y0).max()
if __name__=='__main__':
    TH={}
    with Pool(2) as p:
        for N in(192,384,768):
            M=np.zeros((NN,NN));t=time.time()
            for L,kp in p.imap(is_,[(N,list(range(i,min(i+16,NN),2))) for i in range(0,NN,16)]):
                for j,c in L:M[:,j]=c
            th,X,Y,ka,sg,mod=ozler(M);TH[N]=th;np.savez(VERI/('mon%d.npz'%N),M=M);print(N,'kapanma %.1e'%kp,'| |lam|-1 | %.1e'%abs(mod).max(),round(time.time()-t),'s',flush=True)
    for a,b_ in((192,384),(384,768)):print(a,b_,'aci farki en buyuk %.1e'%abs(TH[a]-TH[b_]).max())
    for m in((-5,-20,25),(-6,13,15,-28),(-3,10,16,-23)):
        for N in TH:
            a=sum(np.sign(s)*TH[N][abs(s)-1] for s in m);print(m,N,'Delta %.9e'%(a-P2*round(a/P2)))
