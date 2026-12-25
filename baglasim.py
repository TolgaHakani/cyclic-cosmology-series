# 32 kip: secilmis satirlar. liste.json: [[carpanlar(4 isaretli)], ...] ; her satir icin secilen yonler
from katsayi import *
import katsayi as K,pickle,sys
def calis(ts,f2,f3,etiket):
    t0=time.time();D=pickle.load(open(f3,'rb')) if f3.exists() else {}
    if f2.exists():K.Q2.update(pickle.load(open(f2,'rb')))
    ts=[t for t in dict.fromkeys(ts) if t not in D];pr=set()
    for t in ts:
        for i,j in((0,1),(0,2),(1,2)):pr.add(can((t[i],t[j]))[0])
    kal={p for p in pr if p not in K.Q2};print(etiket,'uclu',len(ts),'yeni cift',len(kal),flush=True);ort=[]
    ad=[x*q for x in range(1,33) for q in(1,-1)]
    while kal:
        en=None
        for p_ in list(kal)[:12]:
            for s in ad:
                c={can(p_)[0],can((p_[0],s))[0],can((p_[1],s))[0]}&kal
                if en is None or len(c)>len(en[1]):en=((p_[0],p_[1],s),c)
        ort.append(en[0]);kal-=en[1]
    print('ikinci',len(ort),flush=True)
    with Pool(2) as p:
        for r in p.imap_unordered(ikili,ort):
            for q,v in r:key,es=can(q);K.Q2[key]=v.conj() if es else v
    pickle.dump(K.Q2,open(f2,'wb'));print('ikinci bitti',round(time.time()-t0),flush=True)
    with Pool(2) as p:
        for i,(t,R) in enumerate(p.imap(ucuncu,(hazirla(t) for t in ts))):
            D[t]=np.array([K.Y[j-1]@R for j in range(1,33)])/norm3(t)
            if i%10==9 or i==len(ts)-1:pickle.dump(D,open(f3,'wb'));print(etiket,i+1,len(ts),round(time.time()-t0),flush=True)
def satir(m,kk,c0=.001):pass
if __name__=='__main__':
    init();merkez()
    d3=lambda F,x:(-x if x<0 else x,tuple(sorted((lambda G:(G if x<0 else [-q for q in G]))([q for i,q in enumerate(F) if i!=F.index(x)]))))
    oz=[]
    for F in([1,1,17,-18],):
        for x in sorted(set(F)):oz.append(d3(F,x)[1])
    for a in(1,5,20,25):
        oz+=[d3([a,-a,28,-27],-27)[1],d3([a,-a,28,-27],28)[1]]
        for d in(17,18,27,28):oz.append(tuple(sorted((d,a,-a))))
    calis(oz,VERI/'q2_32.pkl',VERI/'uc32.pkl','ozel')
    # 32 kip, |Delta|<c0 , |m|=4 : tek yon (en buyuk kip numarasi olan carpan)
    th=K.th;import itertools as it
    c0=float(sys.argv[1]);S={}
    A=[x*q for x in range(1,33) for q in(1,-1)]
    ang=lambda s:th[abs(s)-1]*np.sign(s)
    for F in it.combinations_with_replacement(A,4):
        if any(-x in F for x in F):continue
        a=sum(map(ang,F));d=a-P2*round(a/P2)
        if abs(d)<c0:
            G=tuple(sorted(-x for x in F));key=max(tuple(sorted(F)),G);S[key]=d
    L=sorted(S,key=lambda q:abs(S[q]));print('32 kip ||m||=4 satir',len(L),flush=True);pickle.dump([(q,S[q]) for q in L],open(VERI/'liste32.pkl','wb'))
    ts=[]
    for F in L:
        x=max(F,key=abs);ts.append(d3(list(F),x)[1])
    calis(ts,VERI/'q2_32.pkl',VERI/'uc32.pkl','liste')
