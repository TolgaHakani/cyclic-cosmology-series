"""İkinci sınama. Kayıtlı ondalık tohumu girdi olarak alır. Python 3."""
import csv
import hashlib
import itertools
import math
from pathlib import Path
from random import Random
from statistics import mean

HERE=Path(__file__).resolve().parent
assert hashlib.sha256((HERE/'PROTOKOL.md').read_bytes()).hexdigest()=='95fb69add579a37bcec580bcca0fd9f7e21641d576691970120af411801dc996'
seed=int((HERE/'tohum.txt').read_text())
rng=Random(seed)

def rk(m,r,g,n):
    h=(r-1)/n
    y=1.
    def f(a,x):return -g*(a**(m-1))*x
    for i in range(n):
        a=1+h*i
        d=h*f(a,y)
        e=h*f(a+h/2,y+d/2)
        k=h*f(a+h/2,y+e/2)
        l=h*f(a+h,y+k)
        y+=(d+2*e+2*k+l)/6
    return y

def dene(r,u,g):
    m=(1.5,2.)[u]
    J=(r**m-1)/m
    def hedef(x):return 2*x*(1-x) if not g else 1-2*x*(1-x)
    def sec(z):return int(hedef(z[0])>=hedef(z[1]))
    denetimler=[[rk(m,r,gamma,n) for gamma in (.10,.15)] for n in (512,2048)]
    yi=[sec(z) for z in denetimler]
    if yi[0]!=yi[1]:raise ArithmeticError('Adım farkında etiket değişti')
    analitik=[math.exp(-gamma*J) for gamma in (.10,.15)]
    delta=max(abs(y-x) for z in denetimler for y,x in zip(z,analitik))
    puanlar=[hedef(x) for x in denetimler[1]]
    karar=[sec(analitik),1,int(bool(u or g)),u^g,int(J>=5.623991486459236)^g]
    return [r,u,g,*puanlar,yi[0],*karar,delta]

etiket=['R','u','g','puan_A','puan_B','dogru','kapali','hepA','veya','xor','esik','fark']
cols=['kapali','hepA','veya','xor','esik']
def yaz(name,rows):
    with (HERE/name).open('w',encoding='utf-8',newline='') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow(etiket)
        w.writerows(rows)
def say(rows):return [sum(row[5]==row[6+j] for row in rows) for j in range(5)]

def calistir():
    sonuc=[]
    full=[]
    for R in (4,3,5):
        tum={(u,g):dene(R,u,g) for u,g in itertools.product((0,1),repeat=2)}
        seri=[tum[rng.randrange(2),rng.randrange(2)] for _ in range(128)]
        sonuc+=seri
        full+=list(tum.values())
        print(R, 'kararlar', ''.join('BA'[a[5]] for a in tum.values()))
        print('Hücre sayı ve sırası', [(k,seri.count(v)) for k,v in tum.items()])
        print('128 deneme',dict(zip(cols,say(seri))))
        print('Tüm hücrelerde doğru /4',dict(zip(cols,say(list(tum.values())))))
    yaz('yeni_384.csv',sonuc)
    yaz('tum_kosullar.csv',full)
    print('Kapalı çözümle en büyük mutlak fark',max(v[-1] for v in full))
    print('Birincil karar verici 108 eşiğini geçti mi?',say(sonuc[:128])[0]>=108)
if __name__=='__main__':calistir()
