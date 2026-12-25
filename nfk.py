from tas8 import *
import pickle
nl=ct.CDLL(str(W/'nf8.so'));iv=np.ctypeslib.ndpointer(np.int32,flags='C');nl.nf.argtypes=[ct.c_int,iv]+[vec]*8+[ct.c_double,ct.c_long,ct.c_long,vec,vec,ct.c_double,ct.c_int,iv,vec,vec,vec];nl.nf.restype=None
def yukle():
    q=np.load(VERI/'g32.npz');N=np.load(VERI/'B32.npz')['N'];return dict(F=q['F'].astype(np.int32),d=q['d'],g=q['g'],w=q['w'],ka=q['ka'],N=(N+N.T)/2)
def alti(m):
    q=np.load(VERI/'g6.npz');return dict(m,F6=q['F'].astype(np.int32),d6=q['d'],g6=q['g'])
def nf(m,v,h,sub,nout,n0=0.):   # v[32,8] karmasik -> v(n), H
    vv=np.zeros((32,2,8));vv[:,0]=v.real;vv[:,1]=v.imag;vv=vv.ravel();o=np.empty(nout*512);H=np.empty(nout*8)
    nl.nf(len(m['d']),np.ascontiguousarray(m['F']).copy(),np.array(m['d']),np.ascontiguousarray(m['g'].real).copy(),np.ascontiguousarray(m['g'].imag).copy(),np.ascontiguousarray(m['N']).copy(),m['ka'].copy(),Ac,Bc,vv,h,sub,nout,o,H,n0,*((len(m['d6']),np.ascontiguousarray(m['F6']).copy(),np.array(m['d6']),np.ascontiguousarray(m['g6'].real).copy(),np.ascontiguousarray(m['g6'].imag).copy()) if 'd6' in m else (0,np.zeros((1,6),np.int32),np.zeros(1),np.zeros(1),np.zeros(1))))
    o=o.reshape(nout,32,2,8);return o[:,:,0]+1j*o[:,:,1],H.reshape(nout,8)
def normal(z):  # dogrusal izdusum -> 2. derece duzeltilmis normal koordinat ; z[32,8]
    y=z.copy();A=[a for j in range(1,33) for a in(j,-j)];T_={}
    for i,a in enumerate(A):
        for c in A[i:]:T_[(a,c)]=(K.Y@ikinci(a,c)[0])*(.5 if a==c else 1.)
    al=lambda y,s:y[s-1] if s>0 else y[-s-1].conj()
    for _ in range(6):y=z-sum(np.outer(t,al(y,a)*al(y,c)) for (a,c),t in T_.items())
    return y
