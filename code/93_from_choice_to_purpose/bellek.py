"""Makale 93, ikinci taslak. Kısmi bellek, müdahale ve bilgi değeri.
Kesirlerle doğrudan olasılık sayımı. Ölçülmüş veri kullanılmaz.
"""
from fractions import Fraction as Q
from itertools import product
from pathlib import Path
from collections import defaultdict
from decimal import Decimal, localcontext, ROUND_CEILING
import csv

BASE = Path(__file__).resolve().parent
SIGNS = (-1, 1)
GRID = [Q(i, 4) for i in range(5)]
CELLS = tuple(product(SIGNS, (0, 1), (0, 1)))
d, k = Q(9,50), Q(9,500)  # t=1
pf = [1-d,d]
qf = [Q(57,205),Q(2,5)]
GAIN = k*k/(d*(1-d))
J = k*k*sum(1/(pf[f]*qf[f]*(1-qf[f])) for f in (0,1))
V = GAIN*J
D = 16*k*k
assert GAIN == Q(9,4100) and J == Q(213,22496) and V == Q(1917,92233600)

def emit(h,a):
    s,f,w=a
    # D veya ters D verildiğinde her sorunun başlangıç riski 0,30.
    on=Q(4+s*h,10)
    risk=on if f else (Q(3,10)-d*on)/(1-d)
    return pf[f]*(risk if w else 1-risk)/2

def z(a):
    s,f,w=a
    return s*(2*f-1)*(2*w-1)

def change_s(a,r):
    return (r*a[0],)+a[1:]

def generate(rho,alpha,leak=False):
    # Gizli ortak işaret c ve gürültü n üzerinden doğrudan toplam.
    # key=(müdahale, ilk kayıt, ikinci kayıt). RİSK: sızıntıda S2 etiketi terslenir.
    tab=defaultdict(Q)
    for r,c,n,route in product(SIGNS,SIGNS,SIGNS,(0,1)):
        prior=Q(1,4)*(1+n*rho)/2*(alpha if route else 1-alpha)
        h2=c*n*(r if route else 1)
        for a,b in product(CELLS,repeat=2):
            key=(r,a,change_s(b,r) if leak else b)
            tab[key]+=prior*emit(c,a)*emit(h2,b)
    assert len(tab)==128 and sum(tab.values())==1 and min(tab.values())>=0
    return tab

def moment(tab,marked):
    return sum(p*z(a)*z(b)*(r if marked else 1) for (r,a,b),p in tab.items())

def tv(t,u,arm=None):
    # İki eşit olasılıklı R kolu. Koşullamada kütle iki katına çıkar.
    return sum(abs(t[x]-u[x]) for x in t if arm is None or x[0]==arm)/(2 if arm is None else 1)

def risk(t,mode,reveal):
    # Brier riski. R açık/gizli, her durumda S2,F2 bedelsiz gözlenir.
    # Kontrol W1* gerçek W1 yerine yalnız F1'e göre bağımsız çekilir.
    group=defaultdict(lambda:[Q(0),Q(0)])
    for (r,a,b),p in t.items():
        key=(r if reveal else 0,)+b[:2]
        if mode=='dummy':
            for w in (0,1):
                group[key+a[:2]+(w,)][b[2]]+=p*(qf[a[1]] if w else 1-qf[a[1]])
        else:
            seen={'none':(), 'all':a, 'sf':a[:2], 'sw':a[::2], 'fw':a[1:]}[mode]
            group[key+seen][b[2]]+=p
    assert sum(no+yes for no,yes in group.values())==1
    return sum(no*yes/(no+yes) for no,yes in group.values() if no+yes)

def save(name,head,rows):
    with (BASE/name).open('w',encoding='utf-8-sig',newline='') as f:
        w=csv.writer(f,delimiter=';',lineterminator='\n')
        w.writerow(head.split());w.writerows(rows)

def archive():
    for h in (-1,0,1):
        assert sum(emit(h,a) for a in CELLS)==1
        for a in CELLS:
            assert emit(h,a)==emit(0,a)+h*k*z(a)/2
    assert sum((emit(1,a)-emit(-1,a))**2/(4*emit(0,a)) for a in CELLS)==J
    obs=[]; bids=[]; extremes=[]
    iid=generate(0,0)
    for rho in GRID:
        tr=generate(rho,1); common=generate(rho,0)
        assert tr==generate(rho,0,True) # S2 etiketini değiştirmek aktarım görünümü verir
        assert tv(tr,common,1)==0
        assert tv(tr,common,-1)==D*rho
        assert tv(tr,common)==D*rho/2==tv(common,iid,1)
        assert all(common[1,a,b]==common[-1,a,b] for a,b in product(CELLS,repeat=2))
        for alpha in GRID:
            tab=generate(rho,alpha)
            m=moment(tab,True); b0=moment(tab,False)
            assert m==D*alpha*rho and b0==D*(1-alpha)*rho
            if rho:assert m/(m+b0)==alpha
            for (r,a,b),p in tab.items():
                gamma=rho*(1-alpha+alpha*r)
                assert 2*p==emit(0,a)*emit(0,b)+gamma*k*k*z(a)*z(b)/4
                if rho==1 and alpha==1:
                    extremes.append([r,*a,*b,p,common[r,a,b]])
            assert tv(tab,common)==m/2
            obs.append([rho,alpha,b0,m,tv(tab,common,1),tv(tab,common,-1),
                        tv(tab,common), (1+tv(tab,common))/2, tv(tab,iid,1)])
            gains=[]
            for reveal in (False,True):
                baseline=risk(tab,'none',reveal)
                assert baseline==sum(p*q*(1-q) for p,q in zip(pf,qf))
                for mode in ('sf','sw','fw','dummy'):
                    assert risk(tab,mode,reveal)==baseline
                gains.append(baseline-risk(tab,'all',reveal))
            hide,show=gains
            assert hide==V*rho**2*(1-alpha)**2
            assert show==hide+V*rho**2*alpha**2
            assert show-hide==V*(m/D)**2
            bids.append([rho,alpha,hide,show,show-hide,(show-hide)/GAIN,(show-hide)/V])
    save('yol.csv','rho alfa B M TV_arti TV_eksi TV_dengeli basari_dengeli TV_arti_bagimsiza',obs)
    save('deger.csv','rho alfa V_gizli V_acik fark fark_bolum_DeltaG fark_bolum_V',bids)
    save('hucre128.csv','R S1 F1 W1 S2 F2 W2 aktarim ortak',extremes)
    print('J =',J,'V =',V,'M_max =',D)

def pauli():
    rows=[]
    for p,h in product(GRID,repeat=2):
        # +1 için X, -1 için Y. İki kapının çarpımı +X işaretini korur mu?
        pair={(x,y):(1+p*x)/2*(h*int(y==x)+(1-h)*(1+p*y)/2)
              for x,y in product(SIGNS,repeat=2)}
        assert sum(pair.values())==1
        px=sum(prob for (x,y),prob in pair.items() if x*y==1)
        pz=sum(prob for (x,y),prob in pair.items() if (-1)*(-1)==1)
        assert px==(1+p*p+h*(1-p*p))/2 and pz==1
        rows.append([p,h,px,pz])
    save('pauli.csv','p h X_arti_2 Z_arti_2',rows)

def commands():
    # TH-000 örneği. U(c,x)=c sabit, hem c hem x çift işaretli.
    pairs = [(1,1),(1,-1),(-1,1),(-1,-1)]
    rows = []
    for j,outputs in enumerate(product(SIGNS,repeat=4)):
        f=dict(zip(pairs,outputs))
        matches = int(f[1,1] == 1)
        name='F' if outputs==(1,-1,-1,1) else ('G' if outputs==(1,-1,1,-1) else '-')
        rows.append([j+1,*outputs,matches,name])
    assert len(rows)==16 and sum(r[-2] for r in rows)==8
    assert {r[-1]:r[3] for r in rows if r[-1]!='-'}=={'F':-1,'G':1}
    save('komut.csv','no arti_arti arti_eksi eksi_arti eksi_eksi uyum ornek',rows)

def example():
    a=(1,1,1)
    assert k*z(a)/(2*emit(0,a)) == Q(1,4)
    for alpha,expected in [(1,[Q(17,40),Q(15,40),Q(2,5)]),(0,[Q(17,40)]*3)]:
        law=generate(1,alpha)
        results=[]
        for arm in (1,-1,None):
            q=[sum(mass for (r,x,y),mass in law.items() if (arm is None or arm==r)
                   and x==a and y==(1,1,w)) for w in (0,1)]
            results.append(q[1]/sum(q))
        assert results==expected
        print('Sayfa 16, alfa',alpha, 'riskler',*results)

def plan():
    # Hoeffding yeterli üst sınırı. İnsanların seçimlerine uygulanmaz.
    with localcontext() as ctx:
        ctx.prec=50
        a=Decimal(20).ln().sqrt(); b=Decimal(5).ln().sqrt()
        delta=Decimal(D.numerator)/D.denominator
        tau=delta*a/(a+b)
        n=(2*((a+b)/delta)**2).to_integral_value(rounding=ROUND_CEILING)
        assert n==669553
        assert (-n*tau*tau/2).exp()<=Decimal('0.05')
        assert (-n*(delta-tau)**2/2).exp()<=Decimal('0.20')
        print('Hoeffding için yeterli çift sayısı',n,'eşik',tau)
if __name__=='__main__':
    archive();pauli();commands();example();plan()
    print('Aktarım, ortak neden, etiket hatası, Brier kazancı ve Pauli sayımı doğrulandı.')
