"""Finite random rule formation. Exhaustive enumeration, no Monte Carlo."""
from itertools import product
from fractions import Fraction as Q
from collections import Counter
from math import comb
for m in (2,3,4):
    p=[Q(1)]+[Q(0)]*m
    for n in range(1,33):
        p=[p[j]*Q(j,m)+(p[j-1]*Q(m-j+1,m) if j else 0) for j in range(m+1)]
        exact=sum((-1)**j*comb(m,j)*Q(m-j,m)**n for j in range(m+1))
        assert sum(p)==1 and p[-1]==exact
        if m==4 and n in (4,8,12,16,24,32):print(n,exact,format(float(exact),'.10f'))
    print('Expected completion time, m =',m, sum(Q(m,i) for i in range(1,m+1)))
def run(inputs,bits,mode):
    slots={}
    out=[]
    for i,z in enumerate(inputs):
        if z not in slots:
            slots[z]=bits[z] if mode=='early' else bits[len(slots)]
        out.append(slots[z] if mode!='fresh' else bits[i])
    return tuple(out)
m=4; allmaps=list(product(range(2),repeat=m))
outs=0
for inp in product(range(m),repeat=6):
    cu=Counter(run(inp,u,'early') for u in allmaps)
    cv=Counter(run(inp,u,'deferred') for u in allmaps)
    assert cu==cv
    outs+=sum(cu.values())
print('Input sequences, joint deterministic trials per model, discrepancies:',m**6,outs,0)
assert outs==65536
p=Q(1,2)**(8-4)
print('2 passes through 4 contexts: fresh agreement with first pass',p)
# Uniform 2-state stationary chain: probability of a given change and then n same.
for a in [Q(0),Q(1,2),Q(9,10),Q(1)]:
    n=20
    P=(1-a)*a**n
    print('stay, chance of change and 20 subsequent stays',a,'%.10f'%float(P))
print('Expected changes in 4 independent resampled entries vs pre-drawn intact map',2)
# Single-event complete table. A=1, B=0. XOR is the specified response.
from itertools import permutations
fg=(0,1,1,0)
P=[r for r in allmaps if r[0]!=r[1] and r[2]!=r[3] and r[0]!=r[2] and r[1]!=r[3]]
assert P==[(0,1,1,0),(1,0,0,1)]
# fixed permutations of 4 inputs; enumerate every outcome of the redraw model
for order in permutations(range(4)):
    seq=order+order
    target=tuple(fg[i] for i in seq)
    def hit(tables):
        return Q(sum(tuple(t[i] for i in seq)==target for t in tables),len(tables))
    assert hit(allmaps)==Q(1,16) and hit(P)==Q(1,2) and hit([fg])==1
    assert Q(sum(z==target for z in product(range(2),repeat=8)),256)==Q(1,256)
print('Instant uniform table / symmetric prior / known goal / known impersonal rule / fresh outputs: target twice')
print('1/16 1/2 1 1 1/256')
for n in [1,2,5,10]:
    print('complete passes / log2 G-to-F / log2 G-to-R / log2 G-to-L',n,4,4*n,0)
# Uniform independent target, any selection distribution independent of the target.
for candidates in [allmaps,P,[fg]]:
    assert sum(Q(u==v,len(candidates)*len(allmaps)) for u in candidates for v in allmaps)==Q(1,16)
print('Chance of matching an independent uniform target 1/16 (any rule independent of target)')
