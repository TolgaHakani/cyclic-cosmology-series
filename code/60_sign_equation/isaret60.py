# isaret60.py -- sign equation for the net disk-level tension of p-planes and p-branes
# Plane types, in units of 2^(p-5) D-brane tensions/charges: O+ (T,Q)=(+1,+1), anti-O+ (+1,-1), O- (-1,-1), anti-O- (-1,+1).
# N branes (T,Q)=(1,1) and Nb antibranes (1,-1) in D-brane units. RR charge must vanish; the net tension is minimised over N, Nb.
import itertools
def tmin(a,b,c,d,k=1):               # a=O+, b=anti-O+, c=O-, d=anti-O-; k = 2^(p-5) expressed as a multiple of a unit so N stays integer
    Q=k*(a-b-c+d); T0=k*(a+b-c-d); best=None
    for N in range(0,200):
        Nb=N+Q                       # N - Nb + Q = 0
        if Nb<0: continue
        t=N+Nb+T0
        best=t if best is None else min(best,t)
    return best
bad=0; neg=[]
for a,b,c,d in itertools.product(range(0,6),repeat=4):
    t=tmin(a,b,c,d); f=2*max(a-c,b-d)
    if t!=f: bad+=1
    if t<0: neg.append((a,b,c,d,t))
print("checked",6**4,"configurations; mismatches with T_min = 2 max(n+ - n-, nbar+ - nbar-):",bad)
print("negative net tension in",len(neg),"configurations; all have n- > n+ and nbar- > nbar+:",all(c>a and d>b for a,b,c,d,t in neg))
print("examples (O+, anti-O+, O-, anti-O-, T_min):",neg[:3],"...")
for name,cfg in {"type I (one O9-)":(0,0,1,0),"Sugimoto (one O9+)":(1,0,0,0),"M-theory breaking (O8-, anti-O8-)":(0,0,1,1),"O-/O+ pair replaced by anti pair":(1,0,1,0)}.items():
    print("  %-36s T_min = %+d"%(name,tmin(*cfg)))
