"""H93 | Python 3.9+ | sadece standart kitaplık. Olasılıklar kesirlerle işlenir. Bitler sayısal, binom çıktısı yuvarlatılmıştır.
Girdi xy ve kod sözcükleri 00,01,10,11 sırasıyla 0,1,2,3.
J sorulan konum, W son yanıtın hata göstergesi, F geçersiz kelime uyarısı.
t doğru uyarının gösterilme olasılığı. Değişim denetçiden gizli, oran biliniyor.
"""
from itertools import product
from fractions import Fraction as Q
import csv
from collections import Counter,defaultdict
from pathlib import Path

def write(file,rows):
    with (Path(__file__).resolve().parent / (file+'.csv')).open('w',encoding='utf-8-sig',newline='') as f:
        csv.writer(f,delimiter=';',lineterminator='\n').writerows(rows)

def joint(code,p=Q(1,10),both=Q(1,100)):
    prob=1-2*p+both,p-both,p-both,both
    assert min(prob)>=0 and sum(prob)==1
    # Bayes kararı, her alınan sözcük ve her soru için, girdi ağırlıklarından bulunur.
    z=defaultdict(Q)
    for j,y in product((0,1),range(4)):
        m=[Q(),Q()]
        for x,encoded in enumerate(code):
            m[(x>>(1-j))&1]+=prob[y^encoded]/8
        z[j,int(y not in code),0]+=max(m)
        z[j,int(y not in code),1]+=min(m)
    assert sum(z.values())==1
    return z

def mix(z,t):
    d=sum(v for (j,f,w),v in z.items() if f)
    return {(j,f,w):t*z.get((j,f,w),0)+(1-t)*(d if f else 1-d)*sum(z.get((j,b,w),0) for b in (0,1))
            for j,f,w in product((0,1),repeat=3)}

def groups(z,what):
    out=defaultdict(lambda:[Q(),Q()])
    for (j,f,w),v in z.items():
        if v: out[(j if 'J' in what else None,f if 'F' in what else None)][w]+=v
    return {k:(a+b,b/(a+b)) for k,(a,b) in out.items()}

def risk(z,what,tau=None):
    return sum(m*(q*(1-q) if tau is None else min(q,tau)) for m,q in groups(z,what).values())

def values(z,tau=None):
    base,j,f,jf=(risk(z,s,tau) for s in ('','J','F','JF'))
    return base-f,j-jf,base-j,base-jf

def identity(z):
    d=sum(v for (j,f,w),v in z.items() if f)
    if not 0<d<1: return Q()
    a=groups(z,'JF'); b=groups(z,'J')
    assert all(a[j,1][0]==d/2 for j in (0,1))
    delta=[a[j,1][1]-b[j,None][1] for j in (0,1)]
    return d/(1-d)*(delta[0]-delta[1])**2/4

B,C=(0,0,3,3),(0,0,0,3)
def run():
    zB,zC=joint(B),joint(C)
    assert groups(zB,'F')==groups(zC,'F')
    assert values(zB)==(Q(9,1025),Q(18,1025),Q(1,25),Q(1,25)+Q(18,1025))
    assert values(zC)==(Q(9,1025),Q(9,1025),0,Q(9,1025))
    names=['F_gizli_J','F_acik_J','J_tek','J_ve_F_toplam']
    out=[['kod','basari','alarm','hata_X','hata_Y']+names+['acik_eksi_gizli']]
    freq=Counter(); byprofile=defaultdict(set)
    for code in product(range(4),repeat=4):
        z=joint(code)
        d=sum(v for (j,f,w),v in z.items() if f)
        r=1-sum(v for (j,f,w),v in z.items() if w)
        g=values(z); gap=identity(z)
        q=tuple(v[1] for k,v in sorted(groups(z,'J').items()))
        for t in (Q(),Q(1,4),Q(1,2),Q(3,4),Q(1)):
            a,b,_,_=values(mix(z,t))
            assert b-a==gap*t*t and a==g[0]*t*t and b==g[1]*t*t
        if (r,d)==(Q(7,10),Q(9,50)): freq[tuple(sorted(q)),gap]+=1
        byprofile[r,d,tuple(sorted(q))].add(gap)
        out.append(['k'+''.join(map(str,code)),r,d,*q,*g,gap])
    print('256 kod x 5 eslesme',freq,'farkli kazanc veren ayni profil',sum(len(s)>1 for s in byprofile.values()))
    assert len(freq)==2 and sorted(freq.values())==[8,16] and all(len(s)==1 for s in byprofile.values())
    write('kodlar',out)
    pts={Q(0),Q(1)}
    for z in (zB,zC):
        for s in ('','J','F','JF'):pts.update(q for _,q in groups(z,s).values())
    def diff(u):return values(zB,u)[1]-values(zC,u)[1]
    # Eşikler arasında değerler doğrusaldır. Tüm iç kökleri kesirle bul.
    cuts=sorted(pts)
    for x,y in zip(cuts,cuts[1:]):
        if diff(x)*diff(y)<0:pts.add(x-diff(x)*(y-x)/(diff(y)-diff(x)))
    assert Q(51,182) in pts
    pts.update([Q(1,5),Q(2,5)])
    pts=sorted(pts)
    assert values(zB,Q(1,5))[1]==Q(27,1000) and values(zC,Q(1,5))[1]==0
    assert values(zB,Q(2,5))[1:]==(Q(9,1000),Q(1,20),Q(59,1000))
    assert values(zC,Q(2,5))[1]==Q(18,1000)
    for tau in pts:
        assert values(zB,tau)[3]>=values(zC,tau)[3]
        assert (diff(tau)>0)==(Q(1,82)<tau<Q(51,182))
        assert (diff(tau)<0)==(Q(51,182)<tau<Q(1,2))
    for z in (zB,zC):
        for i in range(4):
            integral2=sum((y-x)*(values(z,x)[i]+values(z,y)[i]) for x,y in zip(pts,pts[1:]))
            assert integral2==values(z)[i]
    write('esikler',[['esik']+['B_'+s for s in names]+['C_'+s for s in names]+['B_eksi_C_ek']]+[[u,*values(zB,u),*values(zC,u),diff(u)] for u in pts])
    print('esikler',pts)
    runs=[['t','olcut','B_ek','C_ek','fark']]
    for tau in (None,Q(1,5),Q(2,5)):
        for t in (Q(),Q(1,4),Q(1,2),Q(3,4),Q(1)):
            a,b=[values(mix(z,t),tau)[1] for z in (zB,zC)]
            runs.append([t,'Brier' if tau is None else tau,a,b,a-b])
    print(*runs[1:],sep='\n');write('eslesme',runs)
    # p sabit. İki hücrenin birlikte bozulma olasılığı değişiyor.
    corr=[['ortak_hata','uyari','B_basari','C_basari','B_ek','C_ek']]
    for a in [Q(),Q(1,100),Q(1,20),Q(1,10)]:
        z,w=[joint(code,both=a) for code in (B,C)]
        corr.append([a,2*(Q(1,10)-a),*(1-sum(u for (_,_,e),u in p.items() if e) for p in (z,w)),values(z)[1],values(w)[1]])
    write('ortak_hata',corr);print('ortak hata',corr)

def matched(alarm_x,alarm_y):
    """Harici göstergeli iki kanal. Girdi, F ve J bağımsız. Her iki yanıtın hatası F verildiğinde bağımsız."""
    d=Q(9,50);q=Q(3,10);z=defaultdict(Q)
    for f in (0,1):
        probs=[v if f else (q-d*v)/(1-d) for v in (alarm_x,alarm_y)]
        assert all(0<=v<=Q(1,2) for v in probs)
        for j,ex,ey in product((0,1),repeat=3):
            mass=(d if f else 1-d)/2
            for e,h in zip((ex,ey),probs):mass*=h if e else 1-h
            z[j,f,(ex,ey)[j]]+=mass
    assert sum(z.values())==1
    return z

def check_matched():
    zx=matched(Q(1,2),Q(3,10));zy=matched(Q(2,5),Q(2,5))
    assert groups(zx,'F')==groups(zy,'F') and groups(zx,'J')==groups(zy,'J')
    assert values(zx)==(Q(9,4100),Q(9,2050),0,Q(9,2050))
    assert values(zy)==(Q(9,4100),Q(9,4100),0,Q(9,4100))
    rows=[['duzen','t','X_risk','Y_risk','X_alarm','Y_alarm','X_sessiz','Y_sessiz','ek_gizli','ek_acik','kazanc_farki']]
    for n,z in [('D',zx),('E',zy)]:
        for t in (Q(),Q(1,4),Q(1,2),Q(3,4),Q(1)):
            zt=mix(z,t);pr=groups(zt,'JF');a,b,_,_=values(zt)
            assert b-a==identity(z)*t*t
            rows.append([n,t,*[groups(zt,'J')[j,None][1] for j in (0,1)],*[pr[j,f][1] for f in (1,0) for j in (0,1)],a,b,b-a])
    write('esit_risk',rows)
    print('D ve E',rows[5],rows[10])

def log_check():
    from math import log2
    def h(q):
        return -sum(v*log2(v) for v in (q,1-q) if v)
    def entropy(z,mask):
        return sum(m*h(q) for m,q in groups(z,mask).values())
    D=matched(Q(1,2),Q(3,10));E=matched(Q(2,5),Q(2,5))
    for pair in [(0,1),(0,2),(1,2)]:
        def proj(z):
            d=defaultdict(Q)
            for keys,p in z.items():d[tuple(keys[k] for k in pair)]+=p
            return d
        assert proj(D)==proj(E)
    rows=[['duzen','H_W','H_W_verilen_J','H_W_verilen_F','H_W_verilen_JF','I_W_J_verilen_F']]
    for n,z in [('B',joint(B)),('C',joint(C)),('D',D),('E',E)]:
        a,b,c,d=[entropy(z,mask) for mask in ('','J','F','JF')]
        rows.append([n,a,b,c,d,c-d])
    assert abs(rows[-2][-1]-.006875918754096322)<1e-12 and abs(rows[-1][-1])<1e-12
    print('bit',rows);write('bit',rows)

def ayir():
    # S=+1: X, S=-1: Y. Eşit ön risk ve eşit uyarı oranı altında.
    d=Q(9,50);q=Q(3,10)
    grid=[Q(i,4) for i in range(-4,5)]
    rows=[['yon_siddeti','eslesme','K','D','D_bolum_tam','G_gizli','G_acik','tum_esikler']]
    E=matched(Q(2,5),Q(2,5))
    for u in grid:
        z0=matched(Q(2,5)+u/10,Q(2,5)-u/10)
        for t in grid[4:]:
            z=mix(z0,t);w0=mix(E,t)
            for mask in ['J','F','']:
                assert groups(z,mask)==groups(w0,mask)
            K=sum(m*(1-2*j)*(f-d)*(w-q) for (j,f,w),m in z.items())
            assert K==Q(9,500)*u*t
            D=K*K/(d*(1-d))
            a,b,c,e=values(z)
            assert c==0 and D==b-a==e-values(w0)[3]==Q(9,4100)*u*u*t*t
            for (j,f),(m,val) in groups(z,'JF').items():
                assert m==(d if f else 1-d)/2
                assert val==groups(z,'F')[None,f][1]+(1-2*j)*(f-d)*K/(d*(1-d))
            ts={Q(0),Q(1)}
            for r in (z,w0):
                for s in ('','J','F','JF'):ts.update(qp for _,qp in groups(r,s).values())
            gains=[values(z,x)[1]-values(w0,x)[1] for x in sorted(ts)]
            assert min(gains)>=0 and (max(gains)>0)==(D>0)
            rows.append([u,t,K,D,D*4100/9,a,b,'OK'])
    write('ayirici',rows)
    print('45 hücre, kesin özdeşlik ve tüm eşik aralıkları doğrulandı.')

def iz_sinamalari():
    """8 üçlü ve 64 ikili kayıt üzerinde ortak işaret ile bağımsız işaretin doğrudan karşılaştırması."""
    from itertools import combinations
    def tv(p,other):
        assert set(p)==set(other)
        return sum(abs(v-other[k]) for k,v in p.items())/2
    def marginal(x,cols):
        out=defaultdict(Q)
        for keys,mass in x.items():
            out[tuple(keys[c] for c in cols)]+=mass
        return out
    def sign(k):
        j,f,w=k
        return (1-2*j)*(2*f-1)*(2*w-1)
    def z(u,t):
        return mix(matched(Q(2,5)+u/10,Q(2,5)-u/10),t)
    def repeat(x):
        return {(a,b):v*p for a,v in x.items() for b,p in x.items()}
    def blend(x,y):
        return {k:(x[k]+y[k])/2 for k in x}
    table=[['theta','t','K','TV_tek','en_iyi_tek','P_Z_arti','TV_iki_ortak','en_iyi_iki_ortak','TV_iki_bagimsiz','E_Z1Z2_ortak']]
    for u,t in product([Q(i,4) for i in range(-4,5)],[Q(i,4) for i in range(5)]):
        a=z(u,t);b=z(Q(),t);m=z(-u,t);K=Q(9,500)*u*t
        for cols in combinations(range(3),2):
            assert marginal(a,cols)==marginal(b,cols)
        for k in a:assert a[k]-b[k]==sign(k)*K/2
        delta=tv(a,b)
        assert delta==2*abs(K) and tv(a,m)==2*delta
        assert delta**2==4*Q(9,50)*Q(41,50)*(values(a)[1]-values(a)[0])
        p=sum(v for k,v in a.items() if sign(k)==1)
        assert p==Q(1,2)+2*K
        assert sum(max(a[k],b[k]) for k in a)/2==(1+delta)/2
        pair=blend(repeat(a),repeat(m));ref=repeat(b);fresh=repeat(blend(a,m))
        corr=sum(v*sign(i)*sign(j) for (i,j),v in pair.items())
        assert blend(a,m)==b and fresh==ref
        assert corr==16*K**2 and tv(pair,ref)==8*K**2
        table.append([u,t,K,delta,(1+delta)/2,p,tv(pair,ref),(1+tv(pair,ref))/2,tv(fresh,ref),corr])
    write('ortak_yon',table)
    print('45 yön ve eşleşme çifti. Sekiz tekil ve 64 ikili kayıt olasılığı denetlendi.')

def binom_denetimi():
    """Üst kuyruk tam sayı olarak toplanır. n ve eşik sabittir. En düşük n iddiası yoktur."""
    from math import comb
    def tail(n,k,p):
        a,b=p.numerator,p.denominator
        term=comb(n,k)*a**k*(b-a)**(n-k);total=term
        for j in range(k,n):
            term,rem=divmod(term*(n-j)*a,(j+1)*(b-a))
            assert rem==0
            total+=term
        return Q(total,b**n)
    rows=[['t','n','esik','H0_p','H1_p','yanlis_pozitif','guc']]
    for t,n,k in [(Q(1),1196,627),(Q(1,2),4783,2449)]:
        p0=Q(1,2);p1=p0+Q(9,250)*t
        alpha=tail(n,k,p0);power=tail(n,k,p1)
        assert alpha<Q(1,20) and power>Q(4,5)
        rows.append([t,n,k,p0,p1,format(float(alpha),'.12f'),format(float(power),'.12f')])
    write('binom',rows)
    print(rows)
if __name__=='__main__':
    run()
    check_matched()
    log_check()
    ayir()
    iz_sinamalari()
    binom_denetimi()
