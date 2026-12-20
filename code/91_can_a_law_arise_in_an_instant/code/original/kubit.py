"""Sonradan belirlenen soru. Tam tarama ve 2 x 2 gerçel matrislerle Born denetimi.
Önceki PROTOKOL.md'den ayrı, keşifsel bir ek. Donanım veya katılımcı kullanılmaz.
"""
from pathlib import Path
from itertools import product
from math import sqrt, comb, exp
from csv import writer
from fractions import Fraction as F

def hedef(u,v,j,g):
    m=1.5 if u==0 else 2.0
    R=4 if j==0 else (3 if v==0 else 5)
    tau=(R**m-1)/m
    def val(gamma):
        a=exp(-gamma*tau)
        p=2*a*(1-a)
        return (1-p if g else p)
    return int(val(.1)>val(.15))

states=list(product((0,1),repeat=4))
ans=[hedef(*s) for s in states]
assert ans==[(u,v)[j]^g for u,v,j,g in states]
# 4 giriş için 2**4 klasik kod ve bellek, soru, hedef için 2**8 çözüm.
scores=[]
for enc in product((0,1),repeat=4):
    for dec in product((0,1),repeat=8):
        scores.append(sum(dec[enc[2*u+v]*4+2*j+g]==y for (u,v,j,g),y in zip(states,ans)))
assert max(scores)==12 and len(scores)==4096
print('Klasik kodlayıcı ve çözücü sayısı',len(scores),'en yüksek isabet',max(scores),'/16')
# X ve Z okumaları. Hedef herhangi bir okumada yalnız cevabın yeniden adlandırılmasıdır.
def born(u,v,j,g,y,eta):
    x,z=eta*(-1)**u/sqrt(2),eta*(-1)**v/sqrt(2)
    rho=[[(1+z)/2,x/2],[x/2,(1-z)/2]]
    assert rho[0][0]*rho[1][1]-rho[0][1]**2 >= -1e-14
    parity=(-1)**(y^g)
    effect=([[.5,parity/2],[parity/2,.5]] if j==0 else [[(1+parity)/2,0],[0,(1-parity)/2]])
    return sum(rho[i][k]*effect[k][i] for i in (0,1) for k in (0,1))
with Path(__file__).with_name('kubit.csv').open('w',encoding='utf-8',newline='') as f:
    w=writer(f,lineterminator='\n')
    w.writerow(['eta','u','v','j','g','correct_A','p_success'])
    for eta in [0,.50,.65,1/sqrt(2),.75,.80,.90,1]:
        vals=[]
        for s,y in zip(states,ans):
            p=born(*s,y,eta); vals.append(p)
            assert abs(p+born(*s,1-y,eta)-1)<1e-13
            assert abs(p-(1+eta/sqrt(2))/2)<1e-13
            w.writerow([eta,*s,y,p])
        print(f'eta={eta:.9f} başarı={sum(vals)/16:.9f} aktarım farkı={100*(sum(vals)/16-.75):+.6f} yüzde puan')
# İleriye yönelik deney için örnek güç hesabı. Tek sabit birincil karar.
n=256
def tail(k,p):
    return sum(comb(n,j)*p**j*(1-p)**(n-j) for j in range(k,n+1))
k=next(k for k in range(192,n+1) if tail(k,F(3,4))<=F(1,100))
print('n, k, P0(K>=k), P0(K>=k-1), ideal güç',n,k,float(tail(k,F(3,4))),float(tail(k-1,F(3,4))),tail(k,(1+1/sqrt(2))/2))
