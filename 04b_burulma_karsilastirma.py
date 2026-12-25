
from tas8 import *
import pickle
def yap(Mf,uf):
    M=np.load(VERI/Mf)['M'];th,X,Y,ka,sg,_=ozler(M);D=pickle.load(open(VERI/uf,'rb'))
    c=np.array([[D[(d,a,-a)][d-1]/(1j*np.exp(1j*th[d-1])) for a in range(1,33)] for d in range(1,33)]).real*np.where(np.eye(32)>0,.5,1.);return np.diag(ka)@c,th
N1,t1=yap('dogrusal192.npz','uc_tam.pkl');N2,t2=yap('dogrusal.npz','uc_tam48.pkl')
print('aci farki',abs(t1-t2).max(),'N farki 2-norm',np.linalg.norm(N1-N2,2),'en buyuk eleman farki',abs(N1-N2).max())
for N in(N1,N2,(N1+N1.T)/2):print('tekil',np.linalg.svd(N,compute_uv=False)[-3:],'asimetri normu',np.linalg.norm(N-N.T,2))
u,s_,v=np.linalg.svd((N1+N1.T)/2);print('en zayif yon',[(i+1,round(float(v[-1][i]),2)) for i in np.argsort(-abs(v[-1]))[:5]])
