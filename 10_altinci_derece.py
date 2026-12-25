# 6. derece katsayilar, yakin rezonansli 4. derece terimler MODELDE TUTULARAK (cift sayim yok)
from tas8 import *
import pickle,itertools as it
from math import factorial
SG=[s for j in range(1,33) for s in(j,-j)]
def kur():
    global th,aw,EX,EY,P0,PM,ka
    init();merkez();K.Q2.update(pickle.load(open(VERI/'q2_tam.pkl','rb')));q=np.load(VERI/'g32.npz');th=K.th;ka=K.ka
    aw={s:np.sign(s)*q['w'][abs(s)-1] for s in SG}
    EX={s:xi(s) for s in SG};EY={s:(K.Y[s-1] if s>0 else K.Y[-s-1].conj()) for s in SG}
    P0=np.eye(NN)-sum(np.outer(EX[s],EY[s]) for s in SG);PM=P0@K.M@P0
AW=lambda S:sum(aw[s] for s in S)
def rez(S):
    a=AW(S);return [(j,a-aw[j]) for j in SG if abs(a-aw[j])<.04]
lam=lambda S:np.prod([la(s) for s in S])
def coz(S,v,res):  # (lam-M)W=v, res yonleri cikarilmis
    l=lam(S);w=np.linalg.solve(l*np.eye(NN)-PM,P0@v)
    for s in SG:
        if s not in res:w=w+EX[s]*(EY[s]@v)/(l-la(s))
    return w
def j3(ts):
    ds=[];us=[]
    for t in ts:
        d={1<<i:EX[s] for i,s in enumerate(t)};u={}
        for a,c in((0,1),(0,2),(1,2)):
            m=(1<<a)|(1<<c);d[m],tt=ikinci(t[a],t[c])
            if tt:u[m]=-tt
        ds.append(d);us.append(u)
    return [(t,r[:,7]) for t,r in zip(ts,tas8(3,ds,us))]
def can3(S):S=tuple(sorted(S));c=tuple(sorted(-x for x in S));return (S,0) if S>=c else (c,1)
F3={}
def W3(S):  # W, {j:R}
    key,es=can3(S)
    if key not in WC:
        R={j:EY[j]@F3[key] for j,_ in rez(key)};WC[key]=(coz(key,F3[key],set(R)),R)
    w,R=WC[key];return (w.conj(),{-j:r.conj() for j,r in R.items()}) if es else (w,R)
WC={}
def kosu(ts):  # gereken 3. dereceler
    ts=[t for t in dict.fromkeys(can3(t)[0] for t in ts) if t not in F3]
    with Pool(2) as p:
        for r in p.imap_unordered(j3,[ts[i:i+8] for i in range(0,len(ts),8)]):F3.update(dict(r))
    return len(ts)
al=lambda t,m:tuple(t[i] for i in range(5) if m>>i&1)
def t5(a):return tas8(5,a,N=48)
def ph(x):return (np.exp(1j*x)-1)/(1j*x) if abs(x)>1e-12 else 1.
def I2(x2,xB):  # int_0^1 e^{i x2 s} int_0^s e^{i xB t}
    s,w=np.polynomial.legendre.leggauss(12);s=(s+1)/2;w=w/2;return sum(w*np.exp(1j*x2*s)*np.array([ph(xB*u)*u for u in s]))
def coklu(slots):
    B3=[m for m in range(32) if bin(m).count('1')==3];B4=[m for m in range(32) if bin(m).count('1')==4]
    print('3. derece',kosu([al(t,m) for t in slots for m in B3]),flush=True)
    ek=[]
    for t in slots:
        for m in B3:
            _,R=W3(al(t,m));r=al(t,31^m)
            ek+=[(j,)+r for j in R]
    print('ek 3. derece',kosu(ek),flush=True);ds=[]
    for t in slots:
        d={1<<i:EX[s] for i,s in enumerate(t)}
        for a in range(5):
            for c in range(a):d[(1<<a)|(1<<c)]=ikinci(t[a],t[c])[0]
        for m in B3:d[m]=W3(al(t,m))[0]
        ds.append(d)
    gr=[slice(i,i+8) for i in range(0,len(slots),8)]
    with Pool(2) as p:R4=[x for r in p.imap(t5,[ds[g] for g in gr]) for x in r]
    for t,d,r in zip(slots,ds,R4):
        for m in B4:
            v=r[:,m].copy()
            for q in B3:
                if q&m==q:
                    c=al(t,m^q)[0]
                    for j,x in W3(al(t,q))[1].items():v-=x*la(c)*ikinci(j,c)[0]
            d[m]=coz(al(t,m),v,())
    print('4. derece bitti',flush=True)
    with Pool(2) as p:R5=[x for r in p.imap(t5,[ds[g] for g in gr]) for x in r]
    return R5
def genlik(t,d,r):   # beslik t -> cikti d ; akis ureteci F5 (turev duzeyi, lam_d ile bolunmus)
    v=EY[d]@r[:,31];x=AW(t)-aw[d];top=0
    for m in range(32):
        if bin(m).count('1')!=3:continue
        B=al(t,m);r_=al(t,31^m);
        for j,x3 in W3(B)[1].items():
            w,R=W3((j,)+r_);v=v-x3*la(r_[0])*la(r_[1])*(EY[d]@w)
            if d in R:
                xB=AW(B)-aw[j];x2=aw[j]+AW(r_)-aw[d];top+=R[d]/(la(d)*ph(x2))*x3/(la(j)*ph(xB))*I2(x2,xB)
    return (v/la(d)-top)/ph(x),v/la(d)
def cik(F,x):
    G=list(F);G.remove(x);return (-x if x<0 else x,tuple(sorted(G if x<0 else [-q for q in G])))
if __name__=='__main__':
    kur();t0=time.time();S6,dl=pickle.load(open(VERI/'liste6.pkl','rb'));S6=S6[:44]
    isl=[(F,8) for F in S6]+[(F,max((s for s in F if s!=8),key=abs)) for F in S6[:4]+[S6[26],S6[28],S6[39]]]
    sl=[cik(F,x) for F,x in isl];R5=coklu([t for _,t in sl]);G=[]
    eski=pickle.load(open(VERI/'bes.pkl','rb'))
    for (F,x),(d,t),r in zip(isl,sl,R5):
        a,_=genlik(t,d,r);mu=np.prod([factorial(t.count(s)) for s in set(t)]);g=a*ka[d-1]/(1j*F.count(x)*mu);g=g.conjugate() if x>0 else g;G.append(g)
        go=eski[t][d-1]/mu*ka[d-1]/(1j*F.count(x)*la(d)) if t in eski else np.nan
        print(F,x,'D %.2e'%AW(F),'g6 %.4g%+.4gi'%(g.real,g.imag),'| eski |g6| %.3g'%abs(go),flush=True)
    np.savez(VERI/'g6.npz',F=np.array(S6),d=np.array([AW(F) for F in S6]),g=np.array(G[:44]));print('BITTI',round(time.time()-t0))
