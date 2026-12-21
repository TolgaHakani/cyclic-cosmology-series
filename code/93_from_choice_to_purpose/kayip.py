"""Makale 93, Taslak 3. Seçici kayıt kaybı altında ayırt edilebilirlik.
İşaret başına 64, toplam 128 hücreyi kesirlerle sayar. Gözlem verisi yoktur.
"""
from fractions import Fraction as F
from decimal import Decimal, localcontext, ROUND_CEILING
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
import bellek as bm

r_set=(-1,1)
base=bm.generate(F(1,2),0)
target=bm.generate(1,F(1,2))
fair=bm.generate(1,0)
assert len(base)==len(target)==128
k=F(9,500)
D=16*k*k
assert D==F(81,15625)
def y(x):
    r,a,b=x
    return bm.z(a)*bm.z(b)
def totals(p,r):
    return sum(m for x,m in p.items() if x[0]==r)
def avg(p,r):
    return sum(m*y(x) for x,m in p.items() if x[0]==r)/totals(p,r)
def moment(p):
    return sum(x[0]*y(x)*m for x,m in p.items())
def contrast(p):
    return (avg(p,1)-avg(p,-1))/2
def select(law,ret):
    kept={x:mass*ret[x] for x,mass in law.items()}
    assert min(ret.values())>=0 and max(ret.values())<=1
    tot=sum(kept.values())
    assert tot>0
    return {x:m/tot for x,m in kept.items()}, {r:totals(kept,r)/totals(law,r) for r in r_set}
def missing_bounds(p,eta):
    low={r:eta[r]*avg(p,r)-(1-eta[r]) for r in r_set}
    high={r:eta[r]*avg(p,r)+(1-eta[r]) for r in r_set}
    return (low[1]-high[-1])/2,(high[1]-low[-1])/2
def row(name,p,eta):
    return [name,1-eta[1],1-eta[-1],totals(p,1),avg(p,1),avg(p,-1),
            moment(p),contrast(p),*missing_bounds(p,eta)]

def losses():
    # 1. Yalnız R'ye bağlı kayıp. Kalan iki kolun oranı 55/45.
    imbalance,etai=select(fair,{x:F(11 if x[0]==1 else 9,12) for x in fair})
    assert totals(imbalance,1)==F(11,20)
    assert moment(imbalance)==D/10 and contrast(imbalance)==0
    # 2. Aynı toplam kayıp. Tutma olasılığı iki kayda ve R'ye bağlı.
    eta=min(base[x]/target[x] for x in base)
    assert eta==F(31,32)
    table=[];ret={}
    for x,b in base.items():
        r,a1,a2=x
        p=bm.emit(0,a1)*bm.emit(0,a2)
        d=k*k*y(x)/8
        # b ve t eşit ön ağırlıklı R dahil ortak kütlelerdir.
        assert 2*b==p+d and 2*target[x]==p+(1+r)*d
        ret[x]=eta*target[x]/b
        table.append([r,*a1,*a2,b,target[x],ret[x],b*ret[x],b*ret[x]/eta])
    selected,etas=select(base,ret)
    assert etas=={r:eta for r in r_set}
    assert selected==target and bm.tv(selected,target)==0
    assert moment(base)==contrast(base)==0
    assert moment(selected)==contrast(selected)==D/2
    assert bm.moment(selected,False)==D/2
    assert avg(selected,1)==D and avg(selected,-1)==0
    assert max(ret.values())==1
    # Rastgele kayıp kontrolü. Kayıp payı aynı, koşullu seçim yok.
    control,etac=select(base,{x:eta for x in base})
    assert control==base and etac==etas
    # Kayıp göstergesi de erişilebilir, kayıp çiftten hiçbir alan kalmazsa.
    cref,etaref=select(target,{x:eta for x in target})
    assert etaref==etas and cref==selected
    assert all(base[x]*ret[x]==target[x]*eta for x in base)
    # Gerçek W2 ile aynı kayıt yasasından hesaplanan karesel kazanç.
    def delta(p):
        def gain(q):return bm.risk(p,'none',q)-bm.risk(p,'all',q)
        return gain(True)-gain(False)
    assert delta(base)==0 and delta(selected)==delta(target)==bm.V/4
    lo,hi=missing_bounds(selected,etas)
    assert lo==eta*D/2-(1-eta) and hi==eta*D/2+(1-eta) and lo<0<hi
    bm.save('kayip_128.csv','R S1 F1 W1 S2 F2 W2 ortak hedef tutma tutulan_kutle kosullu_kutle',table)
    no={r:F(1) for r in r_set}
    cases=[('ortak_tam_rho1',fair,no),('yalniz_R',imbalance,etai),('ortak_tam_rho_yarim',base,no),
        ('bagimsiz_kayip',control,etac),('secici_kayip',selected,etas),('hedef_karisim',target,no),('hedef_bagimsiz_kayip',cref,etaref)]
    bm.save('kayip_ozet.csv','durum kayip_arti kayip_eksi P_arti ort_arti ort_eksi ham_M kol_farki_yarisi alt ust',
            [row(*case) for case in cases])
    print('Dengeli kayıp',1-eta,'TV',bm.tv(selected,target),'M',float(moment(selected)),
          'aralık',float(lo),float(hi),'delta V',float(delta(selected)))

def design():
    out=[]
    with localcontext() as ctx:
        ctx.prec=55
        for m in [1,2]:
            a=Decimal(20*m).ln().sqrt();b=Decimal(5).ln().sqrt()
            for s in [1,2,4,10]:
                d=Decimal(D.numerator)/D.denominator/s
                n=(2*((a+b)/d)**2).to_integral_value(rounding=ROUND_CEILING)
                threshold=d*a/(a+b)
                def bounds(size):
                    return Decimal(m)*(-size*threshold**2/2).exp(),(-size*(d-threshold)**2/2).exp()
                fp,miss=bounds(n)
                assert fp<=Decimal('.05') and miss<=Decimal('.20')
                q,z=bounds(n-1)
                assert q>Decimal('.05') or z>Decimal('.20')
                out.append([m,F(1,s),d,int(n),format(threshold,'.14f'),format(fp,'.11f'),format(miss,'.11f')])
    assert [r[3] for r in out[:5]]==[669553,2678210,10712840,66955245,756983]
    bm.save('orneklem.csv','yon_sayisi etki_orani mutlak_M yeterli_cift esik_yuvarlak yanlis_pozitif_siniri kacirma_siniri',out)
if __name__=='__main__':
    losses();design()
    print('Kayıp, 128 hücre eşitliği, kontrol ve örneklem sınırları doğrulandı.')
