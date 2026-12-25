
from taban import *
import re,json,itertools
from multiprocessing import Pool
from math import factorial
P2=2*np.pi;NS=128
nm=[1,5,20,25,11,12,31,21,26,8,24,17];rows=[]
# --- dogrusal kisim
def lin(js):
    I=np.eye(NN);R=tas({1<<i:I[j]+0j for i,j in enumerate(js)},192);return [(j,R[:,1<<i].real) for i,j in enumerate(js)]
def dogrusal(p):
    F=VERI/'dogrusal192.npz'
    if not F.exists():
        M=np.zeros((NN,NN))
        for r in p.imap(lin,[list(range(i,min(i+3,NN))) for i in range(0,NN,3)]):
            for j,c in r:M[:,j]=c
        np.savez(F,M=M)
    return np.load(F)['M']
def ozler(M):
    n1=33;Gm=block_diag(-6.,f.evaluate(b.q+y0[1:n1],np.zeros(k))[3])*np.exp(3*y0[0]);O=np.block([[np.zeros((n1,n1)),Gm],[-Gm.T,np.zeros((n1,n1))]])
    l,V=np.linalg.eig(M);l2,Lf=np.linalg.eig(M.T);o=[i for i in np.argsort(np.angle(l)) if np.angle(l[i])>1e-4];th=np.angle(l[o]);X=[];Y=[];ka=[];sg=[];mod=[]
    for i in o:
        v=V[:,i]/np.linalg.norm(V[:,i]);j=np.argmax(abs(v));v=v*abs(v[j])/v[j];u=Lf[:,np.argmin(abs(l2-l[i]))];u=u/(u@v);X.append(v);Y.append(u);ka.append((-1j*v.conj()@O@v).real);sg.append(1 if j<n1 else -1);mod.append(abs(l[i])-1)
        S=np.r_[np.ones(n1),-np.ones(n1)];assert abs(S*v.conj()-sg[-1]*v).max()<1e-6,(i,abs(S*v.conj()-sg[-1]*v).max())
    return th,np.array(X),np.array(Y),np.array(ka),np.array(sg),np.array(mod)
def init():
    global M,th,X,Y,ka,sg,lam
    M=np.load(VERI/'dogrusal192.npz')['M'];th,X,Y,ka,sg,_=ozler(M);lam=np.exp(1j*th)
xi=lambda s:X[s-1] if s>0 else X[-s-1].conj()      # s: +-kip numarasi (1..32)
la=lambda s:lam[s-1] if s>0 else lam[-s-1].conj()
def can(p):  # cift anahtari, eslenik mi
    p=tuple(sorted(p));q=tuple(sorted(-x for x in p));return (p,False) if p>=q else (q,True)
def ikili(tr):  # en cok uc isaretli kip -> cift ikinci turevler
    R=tas({1<<i:xi(s) for i,s in enumerate(tr)},NS);return [((tr[i],tr[j]),R[:,(1<<i)|(1<<j)]) for i in range(len(tr)) for j in range(i)]

# --- ikinci derece yok etme
def merkez():
    global C1,f0
    f0=alan({})[:,0].real;kk=b.kap;b.kap=kap;C1=np.array([(8*(constraint(b,y0+h*e)-constraint(b,y0-h*e))-(constraint(b,y0+2*h*e)-constraint(b,y0-2*h*e)))/(12*h) for h in(1e-4,) for e in np.eye(NN)]);b.kap=kk
def C2(p):
    kk=b.kap;b.kap=kap;h=2e-2/np.linalg.norm(p)*.1
    g=lambda t:constraint(b,y0+t*p);r=(-g(2*h)+16*g(h)-30*g(0)+16*g(-h)-g(-2*h))/(12*h*h);b.kap=kk;return r
Q2={}      # can(pair)->ikinci turev
WW={};TAU={}
def ikinci(a,c):  # W_ac, tau
    key,es=can((a,c))
    if key not in WW:
        p,q=key;v=Q2[key];l=la(p)*la(q)
        if p!=-q:WW[key]=np.linalg.solve(l*np.eye(NN)-M,v);TAU[key]=0.
        else:
            z=xi(p);cc=C2(z.real)+C2(z.imag);A=np.zeros((NN+2,NN+1));A[:NN,:NN]=np.eye(NN)-M;A[:NN,NN]=f0;A[NN,:NN]=C1;A[NN+1,:NN]=f0
            s_=np.linalg.lstsq(A,np.r_[v.real,-cc,0],rcond=1e-13)[0];WW[key]=s_[:NN]+0j;TAU[key]=s_[NN]
            if np.linalg.norm(A@s_-np.r_[v.real,-cc,0])>1e-6*np.linalg.norm(v):print('uyari',key,np.linalg.norm(A@s_-np.r_[v.real,-cc,0]),np.linalg.norm(v),flush=True)
    return (WW[key].conj() if es else WW[key]),TAU[key]
def hazirla(tr):
    d={1<<i:xi(s) for i,s in enumerate(tr)};tt=[]
    for i,j,m in((0,1,3),(0,2,5),(1,2,6)):
        w,t=ikinci(tr[i],tr[j]);d[m]=w;tt.append((t,tr[3-i-j]))
    return tr,d,tt
def ucuncu(a):
    tr,d,tt=a;R=tas(d,NS)[:,7]
    for t,s in tt:
        if t:R=R-t*alan({1:xi(s)*la(s)})[:,1]    # kesite geri donus
    return tr,R
def yonler(t):  # satir -> [(cikti kipi d, girdiler, eslenik mi, carpan)]
    F=[int(q) for q in t[:4]];o=[]
    for x in sorted(set(F)):
        G=F.copy();G.remove(x)
        if x<0:o.append((-x,tuple(sorted(G)),False,F.count(x)))
        else:o.append((x,tuple(sorted(-q for q in G)),True,F.count(x)))
    return o
def norm3(tr):return np.prod([factorial(tr.count(x)) for x in set(tr)])
