
# makale sekillerinin verisi -> sekil_veri.npz
from nfk import *
init();merkez();m=yukle();th=ozler(np.load(VERI/'mon768.npz')['M'])[0];nph=np.load(VERI/'fiz.npz')['n'].astype(int);ka=K.ka
D=pickle.load(open(VERI/'uc32.pkl','rb'));L=pickle.load(open(VERI/'liste32.pkl','rb'))
def cik(F,x):
    G=list(F);G.remove(x);return (-x if x<0 else x,tuple(sorted(G if x<0 else [-q for q in G])))
q=[];g=[];de=[]
for F,d in L:
    x=max(F,key=abs);j,t=cik(F,x)
    if t not in D:continue
    y=-d if x>0 else d;c=D[t][j-1]*ka[j-1]/(1j*F.count(x)*np.exp(1j*th[j-1])*(np.exp(1j*y)-1)/(1j*y));a=sum(np.sign(s)*th[abs(s)-1] for s in F)
    q.append(abs(sum(int(np.sign(s))*nph[abs(s)-1] for s in F)-int(round(a/P2))));g.append(abs(c));de.append(d)
q=np.array(q);g=np.array(g);print('satir',len(q),'kuanta0',(q==0).sum(),'medyan',np.median(g[q==0]),'en buyuk',g[q==0].max(),'| kuanta>0',(q>0).sum(),'en buyuk',g[q>0].max(),'medyan',np.median(g[q>0]))
# dogrudan / indirgenmis, guclu yedi 0.05
a=np.load(VERI/'uzun_s1.npz');e=4;print(a['ad'][e]);Z=a['Z'][:,:,e].astype(complex);n=len(Z);z0=np.load(VERI/'nf_bas.npz')['z'][1];V,_=nf(m,z0*np.exp(-1j*m['w'])[:,None],1.,1,n-1,1.);V=np.concatenate([(z0*np.exp(-1j*m['w'])[:,None])[None],V])[:,:,e]
k5=np.ones(65)/65;J=np.array([1,5,17,20,21,24,25]);I1=np.array([np.convolve(abs(Z[:,j-1])**2,k5,'valid') for j in J]);I2=np.array([np.convolve(abs(V[:,j-1])**2,k5,'valid') for j in J]);w=abs(m['w']*m['ka'])/T/5.403262664499139e-06
print('en buyuk fark (enerji birimi)',abs((I1-I2)*w[J-1][:,None]).max(),'duzey',(I1*w[J-1][:,None]).max())
np.savez(VERI/'sekil_veri.npz',q=q,g=g,th=th,wf=m['w'],ka=ka,J=J,I1=I1*w[J-1][:,None],I2=I2*w[J-1][:,None])
