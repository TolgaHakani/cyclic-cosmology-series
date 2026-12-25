from katsayi import *
import katsayi as K
jj=ct.CDLL(str(W/'jet2.so'))
for q in(2,3,4,5):
    F_=getattr(jj,'akis%d'%q);F_.argtypes=ag+[vec,vec,vec,vec,ct.c_double,ct.c_int];F_.restype=None
def tas8(nv,ds,taus=None,N=64):
    """ds: en cok 8 sozluk {maske:vektor}; taus: {maske:tau} (sure T+tau). Donus: [NN,2^nv] listesi"""
    C=1<<nv;a=np.zeros((NN,2,C,8));t=np.zeros((2,C,8));a[:,0,0,:]=y0[:,None]
    for l in range(8):
        for m,v in ds[l%len(ds)].items():a[:,0,m,l]=np.real(v);a[:,1,m,l]=np.imag(v)
        if taus:
            for m,v in taus[l%len(ds)].items():t[0,m,l]=np.real(v)/T;t[1,m,l]=np.imag(v)/T
    a=np.ascontiguousarray(a).ravel();getattr(jj,'akis%d'%nv)(*prm,Ac,Bc,a,t.ravel(),T,N);a=a.reshape(NN,2,C,8);return [a[:,0,:,l]+1j*a[:,1,:,l] for l in range(len(ds))]
