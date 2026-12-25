
from baglasim import *
import collections,itertools as it
if __name__=='__main__':
    init();merkez();th=K.th;ka=K.ka;wf=th-P2*np.load(VERI/'fiz.npz')['n'];A=sorted([x*q for x in range(1,33) for q in(1,-1)]);an={s:th[abs(s)-1]*np.sign(s) for s in A};aw={s:wf[abs(s)-1]*np.sign(s) for s in A}
    tot=q0=0;L8=[]
    for F in it.combinations_with_replacement(A,4):
        if any(-x in F for x in F) or F<tuple(sorted(-x for x in F)):continue
        a=sum(an[x] for x in F);d=a-P2*round(a/P2)
        if abs(d)<.04:
            tot+=1
            if abs(sum(aw[x] for x in F)-d)<1e-6:
                q0+=1
                if any(abs(x)==8 for x in F):L8.append((abs(d),F,d))
    L8.sort();print('satir',tot,'kuanta 0',q0,'kip 8 li',len(L8),flush=True)
    cik=lambda F,x:(-x if x<0 else x,tuple(sorted((lambda G:(G if x<0 else [-q for q in G]))([q for i,q in enumerate(F) if i!=F.index(x)]))))
    S=[(d,F,max(F,key=abs)) for _,F,d in L8[:8]]
    calis([cik(list(F),x)[1] for _,F,x in S],VERI/'q2_32.pkl',VERI/'uc32.pkl','kip8')
    D=pickle.load(open(VERI/'uc32.pkl','rb'))
    for De,F,x in S:
        j,tr=cik(list(F),x);y=-De if x>0 else De;v=D[tr][j-1]*ka[j-1]/(1j*F.count(x)*np.exp(1j*th[j-1])*(np.exp(1j*y)-1)/(1j*y));print(F,'D %.5f |g| %.4g r2g/D %.2e'%(De,abs(v),2e-6*abs(v)/abs(De)))
