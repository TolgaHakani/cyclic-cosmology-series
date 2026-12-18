"""Makale 74 | Araştırma kontrolü, 18 Aralık 2026. Python >= 3.9, standart kitaplık.
python3 bao74.py
Sabit veri kopyası: DESI DR2, CobayaSampler/bao_data, desi_bao_dr2/
desi_gaussian_bao_ALL_GCcomb_{mean,cov}.txt. 1'den sayılan 3,5,7,9,11,12
satırlarının D_H/r_d marjinalleri. İkinci sınama arXiv:2503.14738v3,
Tablo I'in yuvarlanmış değerleriyle yapılır. Aynı verinin iki sürümü.
Kiriş ve kayıp alt sınırları, sonlu ondalık girdiler için kesirlerle denetlenir.
Hesap sonuçları önceden seçilmiş bir modelin resmî anlamlılık testi değildir.
"""
from decimal import Decimal as D, localcontext
from fractions import Fraction as F
from itertools import combinations
from math import exp, pi, sqrt, erfc, asinh, tan

# z, D_H/r_d, varyans, yayımlanmış tablodaki merkez ve hata
DATA = """
0.510 21.86294686 0.183928040 21.863 0.425
0.706 19.45534918 0.111469198 19.455 0.330
0.934 17.64149464 0.0404183878 17.641 0.193
1.321 14.17602155 0.0504233092 14.176 0.221
1.484 12.81699964 0.268336193 12.817 0.516
2.330 8.631545674846294 0.0102136194 8.632 0.101
"""
def inputs(rounded=False, n=6):
    rows = [list(map(F, t.split())) for t in DATA.strip().splitlines()[:n]]
    z, y, v, m, s = map(list, zip(*rows))
    return ([1+i for i in z], m if rounded else y,
            [i*i for i in s] if rounded else v)

def dec(t):
    return D(t.numerator)/D(t.denominator)

def candidate(X,Y,V):
    # Aday doğru yalnızca bir tanık. Aşağıda optimumluk için ayrıca alt sınır var.
    with localcontext() as ctx:
        ctx.prec=60
        a,b = D('0.04'),D('0.002')
        for _ in range(14):
            u=w=l=m=n=D(0)
            for x,y,v in zip(map(dec,X),map(dec,Y),map(dec,V)):
                t=a+b*x
                g=2*(y-1/t)/(v*t*t)
                f=2*(3-2*y*t)/(v*t**4)
                u+=g; w+=x*g; l+=f; m+=x*f; n+=x*x*f
            det=l*n-m*m
            a,b=a-(n*u-m*w)/det,b-(l*w-m*u)/det
        return F(round(a,24)),F(round(b,24))

def loss(H,Y,V):
    return sum((1/h-y)**2/v for h,y,v in zip(H,Y,V))

def audit(rounded=False,n=6):
    U,Y,V=inputs(rounded,n)
    X=[u**3 for u in U]
    a,b=candidate(X,Y,V)
    L=[a+b*x for x in X]
    Q=loss(L,Y,V)
    # Q değerinin karekökünü yukarı yuvarla, ardından kesin kesir testi uygula.
    B=F(int(sqrt(float(Q))*100)+1,100)
    assert Q<B*B and a>0 and b>0
    S=[F(int(sqrt(float(v))*10**10)+1,10**10) for v in V]
    assert all(s*s>=v for s,v in zip(S,V))
    lo=[1/(y+B*s) for y,s in zip(Y,S)]
    hi=[1/(y-B*s) for y,s in zip(Y,S)]
    # f_i(h)=(1/h-y_i)^2/v_i için f''>0. Hız ve eğim artıklarını sınırla.
    assert all(0<d<=l<=e<F(1,4) and 2*y*e<3 for d,l,e,y in zip(lo,L,hi,Y))
    assert X[1]-X[0]>1 and X[0]<4
    def ratio(i,j,k,r):
        w=(X[j]-X[i])/(X[k]-X[i])
        return ((1-w)+w*r)*((1-w)*U[i]**2+w*U[k]**2/r)/U[j]**2
    # K>=0 uzay eğriliği için dönüşüm. Oran r=h_k/h_i içinde konvekstir.
    ratios=[(max(ratio(i,j,k,r) for r in (lo[k]/hi[i],hi[k]/lo[i])),(i,j,k))
            for i,j,k in combinations(range(n),3)]
    assert max(ratios)[0]<1
    g=[2*(y-1/t)/(v*t**2) for t,y,v in zip(L,Y,V)]
    G0=sum(g); G1=sum(x*gi for x,gi in zip(X,g))
    hinge=[sum(gi*max(x-k,0) for x,gi in zip(X,g)) for k in X[1:-1]]
    assert min(hinge)>0
    # h-L = c + d*x + sum w_j (x-x_j)_+ ; w_j>=0.
    # |h_i-L_i|<1/4 ⇒ |d|<1/2 ve |c|<3.
    lower=Q-3*abs(G0)-abs(G1)
    assert 0<=Q-lower<F(1,10**11)
    print('Tablo I' if rounded else 'Cobaya', n, 'nokta')
    print('a,b =', float(a),float(b),'Q alt / üst =',float(lower),float(Q))
    print('B, en büyük kiriş oranı, üçlü (1 tabanlı) =', float(B),
          float(max(ratios)[0]),tuple(i+1 for i in max(ratios)[1]))
    print('Destek katsayıları:',[round(float(t),4) for t in hinge])
    print('Artıklar (model-veri)/s:',[round(float(1/t-y)/sqrt(float(v)),5)
                                       for t,y,v in zip(L,Y,V)])
    q=float(lower)/2
    if n==5:
        print('P(chi2_5 >= Q alt):',erfc(sqrt(q))+2*sqrt(q/pi)*exp(-q)*(1+2*q/3))
    if n==6:
        print('Gauss varsayımında altı boyutlu elipsoidin dış kuyruk alanı:',
              exp(-q)*(1+q+q*q/2))
        # Basit, bağımsız kontrol. Gauss marjinalleri ve birleşim eşitsizliği.
        i,j,k=0,3,5
        w=float((X[j]-X[i])/(X[k]-X[i]))
        def gap(t):
            h=[1/(float(y)+(1 if m==j else -1)*t*sqrt(float(v)))
               for m,(y,v) in enumerate(zip(Y,V))]
            return h[j]-(1-w)*h[i]-w*h[k]
        left,right=0.,5.
        for _ in range(65):
            mid=(left+right)/2
            if gap(mid)>0: left=mid
            else: right=mid
        print('Üçlü fark, ortak kutu eşiği, 6 marjinal kuyruk toplamı:',
              gap(0),left,6*erfc(left/sqrt(2)))
        # Ölçek serbest, düz madde + sabit terim için tek bir karşılaştırma eğrisi.
        sample=[sqrt(.00090111+.00033324*float(x)) for x in X]
        print('Karşılaştırma eğrisinin Q değeri:',loss(sample,Y,V))
    return lower,Q

def theory():
    # Kinoshita (6), Dahlen ve Zukowski (16)-(19). Uzunluk birimi L.
    p,q,l=3,4,2
    flux=F(q-1); cosm=F((q-1)**2,2)
    assert -6+cosm==-flux/2 and -3+cosm==flux/2
    A=q*(p-1)*flux/(p+q-2)-(q-1)
    B=(p-1)*(q-1)*flux/(p+q-2)
    lam=l*(l+q-1)
    mass=float(A+lam)-sqrt(float(A*A+4*lam*B))
    assert A==F(9,5) and B==F(18,5) and mass<0
    print('b²L², Lambda L², m²L², saf büyüyen dalın çarpanı:',
           flux,cosm,mass,exp(pi*sqrt(-mass)))
    # Küresel de Sitter. Sınırdan epsilon kadar önce geçen beş boyutlu öz zaman.
    for e in (1e-2,1e-4,1e-6):
        print('epsilon, t/L =',e,asinh(1/tan(e)))

if __name__=='__main__':
    theory()
    for rounded in (False,True):
        for n in (6,5):
            audit(rounded,n)
