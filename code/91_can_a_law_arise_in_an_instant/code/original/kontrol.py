"""Makale 91, ön çalışma. Python 3, yalnız standart kütüphane. Veri kullanılmaz."""
import math
import itertools
from fractions import Fraction

def sure(m, r=4.0):
    return (r**m - 1)/m

def puan(g, u):
    x = math.exp(-g*u)
    return x, 4*x*(1-x)

def dogrudan(m, g, n=2048):
    # dx / da = -g a**(m-1) x, a ilk anda 1 ve son anda 4
    def f(a,x): return -g*a**(m-1)*x
    h = 3/n
    x = 1.0
    for j in range(n):
        a = 1+h*j
        k1 = f(a,x)
        k2 = f(a+h/2,x+h*k1/2)
        k3 = f(a+h/2,x+h*k2/2)
        k4 = f(a+h,x+h*k3)
        x += h*(k1+2*k2+2*k3+k4)/6
    return x

def denetle():
    hata=0.
    a,b=.10,.15
    for m in [1.5, 2]:
        u = sure(m)
        xa,fa = puan(a,u)
        xb,fb = puan(b,u)
        for g,x in [(a,xa),(b,xb)]:
            for n in [512,2048]:
                hata=max(hata, abs(dogrudan(m,g,n)-x))
        assert abs(fa-fb-4*(xa-xb)*(1-xa-xb))<1e-14
        assert (fa>fb)==(m==2)
        print(f'm={m:.1f} u={u:.9f} xA={xa:.9f} xB={xb:.9f} FA={fa:.9f} FB={fb:.9f} fark={fa-fb:.9f}')
    print(f'RK4 en büyük mutlak hata, x = {hata:.3g}')
    assert hata<1e-11
    lo,hi=0.,12.
    for i in range(70):
        c=(lo+hi)/2
        if math.exp(-a*c)+math.exp(-b*c)>1: lo=c
        else: hi=c
    us=(lo+hi)/2
    print("Geçiş",us)
    assert sure(1.5) < us < sure(2)
    # Ortak süre çarpanı: u -> t*u. Ayrıca iki hız bağımsız %10 oynasın.
    print("Ortak çarpan",us/sure(2),us/sure(1.5))
    for m,ga,gb in itertools.product((1.5,2.),(.09,.11),(.135,.165)):
        assert (puan(ga,sure(m))[1]>puan(gb,sure(m))[1])==(m==2)
    print("Bağımsız yüzde 10 hız değişiminin sekiz köşesi doğru.")
    q1,q2=Fraction(1,5),Fraction(4,5)
    for e in [Fraction(0),Fraction(1,10),Fraction(3,5)]:
        score=min(max(abs(q1-Fraction(i,100)),abs(q2-Fraction(j,100)))
              for i in range(101) for j in range(101) if Fraction(abs(i-j),100)<=e)
        teorik=max(Fraction(0),(abs(q1-q2)-e)/2)
        assert score==teorik
        print("Örnek olasılıklar, en küçük en büyük hata",str(e),str(score))
if __name__=="__main__":
    denetle()

# İki seçenek kümesi için toplam değişim uzaklığı. Kesirlerle bağımsız kontrol.
def tv(p,q):
    return sum(abs(x-y) for x,y in zip(p,q))/2

def secim():
    F = Fraction
    a,b,c = F(7,10), F(2,10), F(1,10)
    q = F(9,10)
    r = b+c
    p = b/r
    t = (r*p+q)/(1+r)
    d = r*abs(q-p)/(1+r)
    assert t==F(11,13) and d==F(7,130)
    def uzak(s,u):
        return (tv((a,b,c),(1-s,s*u,s*(1-u))), abs(q-u))
    assert uzak(r,t)==(d,d)
    assert max(uzak(r,p))==F(7,30)
    # s=P(B veya C | ABC), u=P(B | BC). 131 x 131 sonlu kontrol.
    denetim=min(max(uzak(F(j,130),F(i,130))) for i in range(131) for j in range(131))
    assert denetim==d
    print("Sabit ağırlık, en iyi t ve en küçük azami uzaklık", t,denetim)
    for S in ['ABC','BC']:
        w={'A':7,'B':2+7*int('A' not in S),'C':1}
        out=[F(w[x],sum(w[y] for y in S)) for x in S]
        assert out==([a,b,c] if S=='ABC' else [q,1-q])
        print("Bağlama duyarlı kural",S,tuple(map(str,out)))
    for j in range(131):
        x=F(j,130)
        assert ((x,1-x)==(1-x,x))==(x==F(1,2))
if __name__=="__main__":
    secim()

# Dört hücre sırasıyla M0, M1, R0, R1. 0 farklı, 1 aynı tür hedefi.
# 0=B, 1=A. Bu bir örnek kodlamadır. Yaratıcıya olasılık atanmaz.
def dort_hucre():
    from random import Random
    from math import comb
    F=Fraction
    dogru=(0,1,1,0)
    def sabit_yon(p):
        return (p[1]-p[0])*(p[3]-p[2])>=0
    def basari(p):
        return sum((pi if yi else 1-pi) for pi,yi in zip(p,dogru))/4
    kose=list(itertools.product((F(0),F(1)),repeat=4))
    sinif=[p for p in kose if sabit_yon(p)]
    assert len(sinif)==14
    assert max(map(basari,sinif))==F(3,4)
    assert min(map(basari,sinif))==F(1,4)
    print('Sabit yön, köşe sayısı ve en iyi başarı',len(sinif),max(map(basari,sinif)))
    n=128
    def kuyruk(k,p):
        return sum(comb(n,j)*p**j*(1-p)**(n-j) for j in range(k,n+1))
    assert kuyruk(107,F(3,4))>F(1,100)>=kuyruk(108,F(3,4))
    for k,p in [(107,F(3,4)),(108,F(3,4)),(108,F(9,10))]:
        print('Binom',n,k,str(p),float(kuyruk(k,p)))
    # Örnek yapay çalışma. Gözlemsel sonuç değildir. Her tur iki bağımsız bit.
    # Etiketler 0=M, 1=R. Amaç 0=farklı tür; 1=aynı tür.
    import csv
    rng=Random(9103)
    say=[0]*4
    with open('yapay_128.csv','w',newline='',encoding='utf-8') as f:
        writer=csv.writer(f,lineterminator='\n')
        writer.writerow(['trial','background','goal','xA','xB','optimal','same_A','one_error_policy','score_policy','bit_policy'])
        for j in range(n):
            u,g=rng.randrange(2),rng.randrange(2)
            m=[1.5,2.][u]
            # Denetim etiketi doğrudan RK4 ile hesaplanır.
            x,y=[dogrudan(m,gamma,512) for gamma in (.1,.15)]
            def hedef(x):
                return 2*x*(1-x) if g==0 else x*x+(1-x)**2
            etiket=int(hedef(x)>hedef(y))
            assert etiket==dogru[2*u+g]
            # Model 3 yalnızca kapalı çözümü ve hedefi kullanır.
            fA, fB=(puan(gamma,sure(m))[1] for gamma in (.1,.15))
            yanitlar=[1,int(bool(u or g)),int(fA>fB) if g==0 else int(fA<fB),u^g]
            for i,a in enumerate(yanitlar):
                say[i]+=int(a==etiket)
            writer.writerow([j+1,'RM'[1-u],('same' if g else 'different'),f'{x:.9f}',f'{y:.9f}',*['BA'[k] for k in [etiket]+yanitlar]])
    assert say[2:]==[128,128]
    print('Yapay örnek, tohum 9103. Her zaman A, VEYA, puan, özel VEYA:',say)

if __name__=='__main__':
    dort_hucre()
