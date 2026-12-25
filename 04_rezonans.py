from tas8 import *
import itertools as it,pickle,sys
init();th=ozler(np.load(VERI/'mon768.npz')['M'])[0];ka=K.ka
# 1) mertebe <=4 rezonanslar (32 kip)
A=[x*q for x in range(1,33) for q in(1,-1)];an=lambda F:sum(np.sign(s)*th[abs(s)-1] for s in F)
for r in(1,2,3,4):
    L=[]
    for F in it.combinations_with_replacement(A,r):
        if any(-x in F for x in F):continue
        a=an(F);L.append((abs(a-P2*round(a/P2)),F))
    L.sort();print('mertebe',r,'adet',len(L),'en kucuk',L[0],L[2])
D=pickle.load(open(VERI/'uc_tam.pkl','rb'));print('uclu',len(D))
if len(D)==1024:
    c=np.array([[D[(d,a,-a)][d-1]/(1j*np.exp(1j*th[d-1])) for a in range(1,33)] for d in range(1,33)]);h=np.diag(np.where(np.eye(32)>0,.5,1.)@np.zeros(32))
    c=c*np.where(np.eye(32)>0,.5,1.)           # norm3
    print('sanal/gercek',abs(c.imag).max()/abs(c.real).max());c=c.real
    N=np.diag(ka)@c;ix=np.array(nm)-1;
    asi=abs(N-N.T);print('asimetri en buyuk',asi.max(),'goreli',(asi/np.maximum(abs(N),1e-9)).max(),'N buyukluk',abs(N).max(),abs(N).min())
    # kosegende d theta/d|z|^2 : R=z(1+i c|z|^2) ; kosegen icin c_dd katsayisi |z_d|^2 icin 1/2*D
    B=np.diag(ka)@c@np.diag(1.)if 0 else N
    B2=(B+B.T)/2;Bk=B2/np.sqrt(np.outer(abs(ka),abs(ka)));Tw=np.where(np.eye(32)>0,2,1)*0+Bk
    np.savez(VERI/'B32.npz',N=N)
    for ad,Q in(('N',N),('olcekli',Bk)):
        sv=np.linalg.svd(Q,compute_uv=False);print(ad,'tekil degerler en buyuk/en kucuk',sv[0],sv[-3:],'kosul',sv[0]/sv[-1],'isaret,logdet',np.linalg.slogdet(Q))
    E_=(N-N.T);print('hata normu ||N-N^T||_2',np.linalg.norm(E_,2),'en kucuk tekil',np.linalg.svd(N,compute_uv=False)[-1])
