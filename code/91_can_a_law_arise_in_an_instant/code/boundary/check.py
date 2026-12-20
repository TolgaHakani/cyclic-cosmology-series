"""H91. Exploratory extension after the initial review. No empirical data.
Reproduce threshold grids with Decimal and compare rules, then vary goal and
constraint independently. Independent of the SciPy code in extension/.
"""
from decimal import Decimal as D, getcontext
from itertools import product
from fractions import Fraction as Q
import csv
from pathlib import Path
getcontext().prec=46
out=Path(__file__).resolve().parent
one=D(1); a=D('.10'); b=D('.15')
def xs(t,a=a,b=b):return (-a*t).exp(),(-b*t).exp()
def switch(a,b):
    lo,hi=D(0),D(20)
    for _ in range(140):
        mid=(lo+hi)/2
        if sum(xs(mid,a,b))>1:lo=mid
        else:hi=mid
    return (lo+hi)/2
def choice(x,c,g):
    # A wins score ties. None admissible => N. g=1 reverses scores.
    eligible=[i for i in (0,1) if x[i]>=c]
    if not eligible:return 'N'
    return 'AB'[max(eligible,key=lambda i:(1-2*g)*x[i]*(1-x[i]))]
def simple(x,c):return 'B' if x[1]>=c else ('A' if x[0]>=c else 'N')
def optimal(t,ta,tb,r):
    return 'N' if t>ta else ('B' if t<=tb and t<r else 'A')
def write(fn,rows):
    with (out/fn).open('w',encoding='utf8',newline='') as file:
        csv.writer(file,lineterminator='\n').writerows(rows)
r=switch(a,b)
print('J*, c*, complement:', r,xs(r)[1],xs(r)[0])
assert abs(sum(xs(r))-1)<D('1e-39')
grid=[['c','J_B','J_A','A','B','N','vs_unrestricted_AB','vs_unrestricted_total','vs_B_first','vs_full_threshold']]
detailed=[['c','J','unrestricted','B_first','constrained','full_threshold']]
for c in map(D,['.60','.55','.50','.45','.43','.42','.40','.35']):
    ta,tb=-c.ln()/a,-c.ln()/b
    rec=[]
    for i in range(200,801):
        t=D(i)/100
        x=xs(t)
        y=choice(x,c,0)
        base=choice(x,0,0)
        simple_y=simple(x,c)
        full=optimal(t,ta,tb,r)
        assert y==full
        assert (simple_y!=y)==(r<=t<=tb)
        assert ((base!=y) and y!='N')==(tb<t<r and t<=ta)
        rec.append((y,base,simple_y,full))
        detailed.append([c,t,base,simple_y,y,full])
    counts=[sum(k[0]==s for k in rec) for s in 'ABN']
    rev=sum(y!=base and y!='N' for y,base,_,_ in rec)
    row=[c,tb,ta,*counts,rev,rev+counts[2],sum(y!=z for y,_,z,_ in rec),sum(y!=v for y,_,_,v in rec)]
    grid.append(row)
    print('c / counts A,B,N / AB vs F / total vs F / vs B-first / vs full:',c,*row[3:])
assert [z[-2] for z in grid[1:]]==[0,0,0,0,0,16,48,137]
assert grid[2][3:]==[199,199,203,164,367,0,0]
write('comparison.csv',grid);write('pointwise.csv',detailed)
t=D(14)/3
A=list(map(D,['.09','.10','.11']));B=list(map(D,['.135','.15','.165']))
cross=[['gamma_A','gamma_B','J','constraint_bit','goal_bit','x_A','x_B','score_choice','OR_choice']]
truth=['B','A','A','A']
for ga,gb in product(A,B):
    x=xs(t,ga,gb)
    assert x[0]>D('.55')>x[1]>D('.40') and sum(x)>1
    for h,g in product((0,1),repeat=2):
        y=choice(x,(D('.40'),D('.55'))[h],g)
        z='BA'[h|g]
        assert y==z==truth[2*h+g]
        cross.append([ga,gb,t,h,g,*x,y,z])
write('cross.csv',cross)
lo=-D('.55').ln()/min(B)
bounds=(-D('.55').ln()/max(A),-D('.40').ln()/max(B),switch(max(A),max(B)))
hi=min(bounds)
assert lo<t<hi
print('Robust open interval:',lo,hi, 'candidate upper bounds',*bounds)
for j in [0,1]:
    best=max(sum('BA'[f[pair[j]]]==y for pair,y in zip(product((0,1),repeat=2),truth)) for f in product((0,1),repeat=2))
    assert best==3
    print('Best one-input table',j,best,'/ 4')
# For these nominal rates varying only c never produces both nonempty
# positive-length discrepancy intervals at one fixed c (different comparators).
for z in grid[1:]:assert not(z[6] and z[8])
# An infinite chain z_n=(1-lambda)r_n+lambda*z_(n+1). Alternating r.
l=Q(1,2); pair=(Q(1,3),Q(2,3))
for i in (0,1):assert pair[i]==(1-l)*i+l*pair[1-i]
for n in (1,5,10,25,50):
    low=Q(0);high=Q(1)
    for i in reversed(range(n)):
        low=(1-l)*(i%2)+l*low
        high=(1-l)*(i%2)+l*high
    assert low<=pair[0]<=high and high-low==l**n
    print('Tail span',n,high-low)
