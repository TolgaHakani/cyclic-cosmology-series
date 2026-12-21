"""Exact binary purpose/source bound. No experimental or personal data.
Python 3.10+. All exhaustive computations are on integers scaled by N or N^2.
"""
from itertools import product
from fractions import Fraction as F
from pathlib import Path
import csv
root=Path(__file__).resolve().parent
N=10
domain=range(N+1)
# a,b = p00,p01 ; c,d = p10,p11. Keep maximum over the two unknown
# mixture weights given only their distance. Both signs are covered.
# For the grid, retain the greatest observed A at each exact (D,E,T).
best={i:-1 for i in product(domain,repeat=3)}
n=0
for a,b,c,d in product(domain,repeat=4):
    D=max(abs(a-b),abs(c-d))
    E=max(abs(a-c),abs(b-d))
    for x,y in product(domain,repeat=2):
        n+=1
        T=abs(x-y)
        v=abs((N-y)*c+y*d-((N-x)*a+x*b))
        assert v<=E*N+min(D,N-E)*T
        best[D,E,T]=max(v,best[D,E,T])
# Allow all smaller D and E; T is the specified input separation.
for D,E,T in product(domain,repeat=3):
    if D:best[D,E,T]=max(best[D,E,T],best[D-1,E,T])
    if E:best[D,E,T]=max(best[D,E,T],best[D,E-1,T])
with (root/'keskin_sinir.csv').open('w',encoding='utf-8',newline='') as f:
    writer=csv.writer(f)
    writer.writerow(['hedef_duyarliligi_ust','ayni_hedefte_sapma_ust','hedef_payi_farki','ongoru','taranan_maksimum'])
    for (D,E,T),v in best.items():
        U=E*N+min(D,N-E)*T
        assert v==U
        writer.writerow([F(D,N),F(E,N),F(T,N),F(U,N*N),F(v,N*N)])
assert n==11**6 and len(best)==11**3
print('binary channels and mixtures:',n,'all exact, sharp bound attained:',len(best))
# Known targets, same mixture fractions, two opposing mappings plus a null control.
th0,th1=F(1,5),F(4,5)
gaps=[]
with (root/'hedef_kontrol.csv').open('w',encoding='utf-8',newline='') as f:
    w=csv.writer(f);w.writerow(['ortam','k0','k1','p0','p1','isaretli_fark'])
    for name,k0,k1 in [('duz',F(1,10),F(9,10)),('ters',F(9,10),F(1,10)),('etkisiz',F(1,2),F(1,2))]:
        p0,p1=[k0+t*(k1-k0) for t in (th0,th1)]
        gaps.append(p1-p0)
        assert (p1-p0)==(th1-th0)*(k1-k0)
        w.writerow([name,k0,k1,p0,p1,p1-p0])
assert gaps==[F(12,25),-F(12,25),0]
print('signed contrasts:',*[str(i) for i in gaps], 'pooled:',sum(gaps))
def lower(y,e,d,delta=F(0)):
    slope=min(d,1-e)
    if y-delta>e+slope: raise ValueError("incompatible")
    return max(0,(y-delta-e)/slope) if slope else F(0)
assert lower(F(3,5),F(1,10),F(19,20))==F(5,9)
assert lower(F(3,5),F(1,10),F(19,20),F(1,50))==F(8,15)
assert lower(F(1,2),F(1),F(1))==0 and lower(0,0,0)==0
try:lower(F(7,10),F(1,10),F(1,2))
except ValueError:pass
else:raise AssertionError
print('bound reverse checks including edge cases OK')

