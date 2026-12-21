"""İkinci denetim. sina.py işlevlerini kullanmaz. Tam sayılı gözlem sayımları."""
from fractions import Fraction as Q
from collections import Counter
from itertools import product
from csv import DictReader,writer
from pathlib import Path
root=Path(__file__).resolve().parent

def read(name):
    with (root/name).open(encoding='utf-8-sig') as f:
        return list(DictReader(f,delimiter=';'))

def all_codes():
    # Tüm olası deterministik çözücüler (her soru için 4 alınan kelimeye 16 karar).
    table=read('kodlar.csv')
    assert len(table)==256 and len({r['kod'] for r in table})==256
    rules=list(product((0,1),repeat=4))
    class_count=Counter()
    for row in table:
        code=tuple(int(c) for c in row['kod'][1:])
        risks=[];alarms=[]
        for col in (0,1):
            events=[]
            for x,y in product((0,1),repeat=2):
                raw=code[2*x+y]
                for e,f in product((0,1),repeat=2):
                    recv=((raw//2+e)%2)*2+(raw%2+f)%2
                    mass=(9 if not e else 1)*(9 if not f else 1)
                    events.append((recv,(x,y)[col],mass))
            assert sum(m for _,_,m in events)==400
            risks.append(Q(min(sum(m for r,b,m in events if policy[r]!=b) for policy in rules),400))
            alarms.append(Q(sum(m for r,b,m in events if r not in code),400))
        assert alarms[0]==alarms[1]==Q(row['alarm'])
        success=1-sum(risks)/2
        assert success==Q(row['basari'])
        assert risks==[Q(row['hata_X']),Q(row['hata_Y'])]
        if success==Q(7,10) and alarms[0]==Q(9,50):
            class_count[tuple(sorted(risks))]+=1
    assert class_count=={(Q(1,10),Q(1,2)):8,(Q(3,10),Q(3,10)):16}

def eight_counts(u):
    # Her tablo için 10.000 birim olasılık kütlesi. Gerçek gözlem verisi yok.
    a={}
    for s in (1,-1):
        # S başına 5.000 kayıt, bunlardan 900 uyarı ve 1.500 hata.
        joint=360+90*s*u
        a[s,1,1]=joint
        a[s,1,0]=900-joint
        a[s,0,1]=1500-joint
        a[s,0,0]=5000-900-1500+joint
    return a

def check_counts():
    d,e,m=[eight_counts(u) for u in (1,0,-1)]
    keys=sorted(d,reverse=True)
    for remove in range(3):
        def drop(a):
            totals=Counter()
            for k,n in a.items():totals[k[:remove]+k[remove+1:]]+=n
            return totals
        assert drop(d)==drop(e)==drop(m)
    # Bütün kararların hangi tablodan geldiğini tahmin etme başarısı.
    def count(rule,first,second):
        return sum((first if bit else second)[k] for bit,k in zip(rule,keys))
    rules=list(product((0,1),repeat=8))
    assert max(count(r,d,e) for r in rules)==10360
    assert max(count(r,d,m) for r in rules)==10720
    assert all(d[k]+m[k]==2*e[k] for k in keys)
    best2=sum(max(d[a]*d[b]+m[a]*m[b],2*e[a]*e[b]) for a,b in product(keys,repeat=2))
    assert Q(best2,4*10000**2)==Q(31331,62500)
    def brier(tab):
        out=Q(0)
        for s,f in product((1,-1),(0,1)):
            no,yes=tab[s,f,0],tab[s,f,1]
            out+=Q(no*yes,(no+yes)*10000)
        return out
    assert brier(e)-brier(d)==Q(9,4100)
    with (root/'sekiz_hucre.csv').open('w',encoding='utf-8-sig',newline='') as f:
        w=writer(f,delimiter=';',lineterminator='\n')
        w.writerow(['S','F','W','D_birim','E_birim','ters_D_birim'])
        for k in keys:w.writerow([*k,d[k],e[k],m[k]])
    print('İkinci sayım başarılı. 256 kod, 16 çözücü / soru, 256 ayırma kuralı, 64 kayıt çifti.')

if __name__=='__main__':
    all_codes()
    check_counts()
