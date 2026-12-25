
# 32x32 eylem (burulma) matrisi: W2 -> 3. derece ; her B_da iki bagimsiz uclu ile
from tas8 import *
import itertools as it,pickle
def w2(ts):
    R=tas8(3,[{1<<i:xi(s) for i,s in enumerate(t)} for t in ts],N=48);return [((t[i],t[j]),r[:,(1<<i)|(1<<j)]) for t,r in zip(ts,R) for i in range(3) for j in range(i)]
def u3(a):
    trs,ds,ta=a;R=tas8(3,ds,ta,N=48);return [(t,np.array([Y_[j]@r[:,7] for j in range(32)])) for t,r in zip(trs,R)]
def HH():   # merkez(), baska fark adimi
    K.f0=alan({})[:,0].real;kk=b.kap;b.kap=kap;h=4e-4
    K.C1=np.array([(8*(constraint(b,y0+h*e)-constraint(b,y0-h*e))-(constraint(b,y0+2*h*e)-constraint(b,y0-2*h*e)))/(12*h) for e in np.eye(NN)]);b.kap=kk
def par(L):return [L[i:i+8] for i in range(0,len(L),8)]
if __name__=='__main__':
    K.M=np.load(VERI/'dogrusal.npz')['M'];K.th,K.X,K.Y,K.ka,K.sg,_=ozler(K.M);K.lam=np.exp(1j*K.th);HH();Y_=K.Y;ka=K.ka;t0=time.time()
    f2=VERI/'q2_tam48.pkl'
    if f2.exists():K.Q2.update(pickle.load(open(f2,'rb')))
    else:
        with Pool(2) as p:
            for i,r in enumerate(p.imap(w2,par([(d,a,-a) for d in range(1,33) for a in range(1,d+1)]))):
                for q,v in r:key,es=can(q);K.Q2[key]=v.conj() if es else v
                if i%10==0:print('ikinci',i,round(time.time()-t0),flush=True)
        pickle.dump(K.Q2,open(f2,'wb'))
    def hz():
        for g in par([(d,a,-a) for d in range(1,33) for a in range(1,33)]):
            ds=[];ta=[]
            for t in g:
                d={1<<i:xi(s) for i,s in enumerate(t)};u={}
                for i,j in((0,1),(0,2),(1,2)):
                    m=(1<<i)|(1<<j);d[m],tt=ikinci(t[i],t[j])
                    if tt:u[m]=-tt if TS else tt
                ds.append(d);ta.append(u)
            yield g,ds,ta
    D={}
    TS=1   # Q2=M W + tau f0 ... : kesite donus suresi -tau
    with Pool(2) as p:
        for i,r in enumerate(p.imap(u3,hz())):
            D.update(dict(r))
            if i%10==0:pickle.dump(D,open(VERI/'uc_tam48.pkl','wb'));print('ucuncu',i,round(time.time()-t0),flush=True)
    pickle.dump(D,open(VERI/'uc_tam48.pkl','wb'));print('BITTI',round(time.time()-t0))
