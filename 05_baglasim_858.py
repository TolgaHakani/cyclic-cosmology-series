# 32 kip: kuantasi 0, |Delta|<0,04 butun 4. derece bilesimler; tas8 ile
from tas8 import *
import itertools as it,pickle
def u3(a):
    trs,ds=a;return [(t,np.array([K.Y[j]@r[:,7] for j in range(32)])/norm3(t)) for t,r in zip(trs,tas8(3,ds))]
def cik(F,x):
    G=list(F);G.remove(x);return (-x if x<0 else x,tuple(sorted(G if x<0 else [-q for q in G])))
if __name__=='__main__':
    init();merkez();K.Q2.update(pickle.load(open(VERI/'q2_tam.pkl','rb')));th=K.th;ka=K.ka;t0=time.time()
    wf=np.load(VERI/'mon768.npz')['M'];th8=ozler(wf)[0];nf=np.load(VERI/'fiz.npz')['n'];w=th8-P2*nf
    A=sorted(x*q for x in range(1,33) for q in(1,-1));S=[]
    aw={s:np.sign(s)*w[abs(s)-1] for s in A}
    for F in it.combinations_with_replacement(A,4):
        if any(-x in F for x in F) or F<tuple(sorted(-x for x in F)):continue
        d=sum(aw[x] for x in F)
        if abs(d)<.04:S.append((F,d))
    print('bilesim',len(S),flush=True);is_=[(F,max(F,key=abs),d) for F,d in S]
    ek=[(F,min(F,key=abs),d) for F,d in sorted(S,key=lambda q:abs(q[1]))[:64]]
    ts=list(dict.fromkeys(cik(F,x)[1] for F,x,_ in is_+ek));f3=VERI/'uc_858.pkl';D=pickle.load(open(f3,'rb')) if f3.exists() else {}
    ts=[t for t in ts if t not in D]
    def hz():
        for i in range(0,len(ts),8):
            g=ts[i:i+8];ds=[]
            for t in g:
                d={1<<i_:xi(s) for i_,s in enumerate(t)}
                for a,c in((0,1),(0,2),(1,2)):
                    d[(1<<a)|(1<<c)],tt=ikinci(t[a],t[c]);assert tt==0
                ds.append(d)
            yield g,ds
    print('uclu',len(ts),flush=True)
    with Pool(2) as p:
        for i,r in enumerate(p.imap(u3,hz())):
            D.update(dict(r))
            if i%10==9:pickle.dump(D,open(f3,'wb'));print(i+1,round(time.time()-t0),flush=True)
    pickle.dump(D,open(f3,'wb'))
    def g(F,x,De):
        j,t=cik(F,x);y=-De if x>0 else De;c=D[t][j-1]*ka[j-1]/(1j*F.count(x)*np.exp(1j*th[j-1])*(np.exp(1j*y)-1)/(1j*y));return c.conjugate() if x>0 else c
    G=np.array([g(*q) for q in is_]);np.savez(VERI/'g32.npz',F=np.array([q[0] for q in is_]),d=np.array([q[2] for q in is_]),g=G,w=w,ka=ka)
    h=[(abs(g(F,x,d)-g(F,max(F,key=abs),d)),abs(g(F,x,d))) for F,x,d in ek];print('iki yol: |g|>20 icin goreli fark en buyuk',max(a/b_ for a,b_ in h if b_>20),'adet',sum(b_>20 for _,b_ in h))
    print('|g| dagilimi',np.percentile(abs(G),[0,25,50,75,100]),'BITTI',round(time.time()-t0))
