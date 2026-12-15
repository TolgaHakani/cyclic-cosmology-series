# isaret60b.py -- verification of the sign equation for the net disk-level tension
#
# General form.  In one sector (fixed p) let the planes carry tensions T_i and RR charges Q_i,
# in units in which one brane has tension 1 and charge +1 (antibrane: tension 1, charge -1).
# RR neutrality fixes N - Nbar = -sum Q_i, so the smallest net tension is
#       T_min = sum_i T_i + | sum_i Q_i | .
# With the four type-II plane types (+1,+1), (+1,-1), (-1,-1), (-1,+1) this is 2 max(n+ - n-, nbar+ - nbar-).
# Type 0 has two RR fields per p; a brane carries (q1,q2) = (+-1,+-1) and tension 1, so
#       T_min = sum_i T_i + max(|Q1|, |Q2|)        (Q1+Q2 even).
import itertools, random, math
random.seed(60)
out = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s); out.append(s)

# ---------- 1. brute force against the closed form, one RR field ----------
TYPES = {"O+":(1,1), "aO+":(1,-1), "O-":(-1,-1), "aO-":(-1,1),      # type II
         "T-":(-1,0), "T+":(1,0), "Q+":(0,1), "Q-":(0,-1), "tach":(0,0)}  # type 0: pure tension, pure charge, tachyon-only
def tmin_brute(planes):
    T0 = sum(TYPES[k][0]*n for k,n in planes.items()); Q = sum(TYPES[k][1]*n for k,n in planes.items())
    best = None
    for N in range(0,80):
        Nb = N + Q
        if Nb < 0: continue
        t = T0 + N + Nb
        best = t if best is None else min(best,t)
    return best, T0, Q
bad = 0; n = 0
for _ in range(20000):
    planes = {k: random.randint(0,4) for k in TYPES}
    b, T0, Q = tmin_brute(planes); n += 1
    if b != T0 + abs(Q): bad += 1
P("1. one RR field: %d random plane contents (nine plane types, 0-4 of each); mismatches with T_min = sum T + |sum Q|: %d" % (n,bad))
bad = 0; n = 0
for a,b_,c,d in itertools.product(range(0,6),repeat=4):
    pl = {"O+":a,"aO+":b_,"O-":c,"aO-":d}; t,_,_ = tmin_brute(pl); n += 1
    if t != 2*max(a-c,b_-d): bad += 1
P("   type-II planes only: %d contents; mismatches with 2 max(n+ - n-, nbar+ - nbar-): %d" % (n,bad))

# ---------- 2. two RR fields (type 0) ----------
def tmin2(T0,Q1,Q2,M=14):
    best = None
    for n1,n2,n3,n4 in itertools.product(range(0,M),repeat=4):      # (1,1),(1,-1),(-1,1),(-1,-1)
        if n1+n2-n3-n4 != -Q1 or n1-n2+n3-n4 != -Q2: continue
        t = T0 + n1+n2+n3+n4
        best = t if best is None else min(best,t)
    return best
bad = 0; n = 0
for T0 in range(-4,5):
    for Q1 in range(-6,7):
        for Q2 in range(-6,7):
            if (Q1+Q2) % 2: continue
            n += 1
            if tmin2(T0,Q1,Q2) != T0 + max(abs(Q1),abs(Q2)): bad += 1
P("2. two RR fields: %d cases; mismatches with T_min = sum T + max(|Q1|,|Q2|): %d" % (n,bad))

# ---------- 3. models from the literature ----------
# (name, sector, plane content, sign of the uncancelled disk-level NS-NS tadpole reported in the source, source)
MODELS = [
 ("type I",                               "9", {"O-":1},            0, "Green-Schwarz; Polchinski-Cai"),
 ("Sugimoto USp(32)",                     "9", {"aO+":1},          +1, "Sugimoto 1999"),
 ("brane susy breaking T4/Z2, 9-sector",  "9", {"O-":1},            0, "Antoniadis-Dudas-Sagnotti 1999"),
 ("brane susy breaking T4/Z2, 5-sector",  "5", {"O+":1},           +1, "Antoniadis-Dudas-Sagnotti 1999"),
 ("O8/anti-O8 pair, no branes",           "8", {"O-":1,"aO-":1},   -1, "Kachru-Kumar-Silverstein 1999; Antoniadis-Dudas-Sagnotti 1998"),
 ("Dudas-Mourad 9D (SO(16)xUSp(16))",     "8", {"O-":1,"aO+":1},   +1, "Dudas-Mourad 2000, sec. 5.1"),
 ("0'B in 10D (U(32))",                   "9", {"Q+":1},           +1, "Sagnotti 1995; Blumenhagen-Font-Luest 1999"),
 ("0'B on T6/Z2, 9-sector",               "9", {"Q+":1},           +1, "Blumenhagen-Kumar 1999; Dudas-Mourad 2000 eq. (124)"),
 ("0'B on T6/Z2, 3-sector",               "3", {"Q+":1},           +1, "Blumenhagen-Kumar 1999; Dudas-Mourad 2000 eq. (124)"),
 ("tachyonic type 0 orientifold, no branes","9",{"T-":1},          -1, "Bianchi-Sagnotti 1990; Bergman-Gaberdiel 1997"),
]
P("3. models from the literature (plane content -> T_min in plane units; sign reported in the source)")
ok = True
for name,sec,pl,sgn,src in MODELS:
    t,T0,Q = tmin_brute(pl); s = (t>0)-(t<0); ok &= (s==sgn)
    P("   %-42s p=%s  planes %-22s T_min=%+d  reported %+d  %s" % (name,sec,str(pl),t,sgn,"agree" if s==sgn else "DISAGREE"))
P("   all agree:", ok)

# ---------- 4. which closed-string sector each type-0B crosscap couples to ----------
# SO(8) characters (O,V,S,C); modular S matrix; Klein bottle = (1/2) sum eps_i chi_i, tree channel = S . eps
S = [[1,1,1,1],[1,1,-1,-1],[1,-1,1,-1],[1,-1,-1,1]]
def tree(eps): return [sum(S[i][j]*eps[i] for i in range(4))//4 for j in range(4)]
KB = {"Omega":(1,1,-1,-1), "Omega(-1)^F_R":(1,1,1,1), "Omega(-1)^f_R":(-1,1,1,-1), "Omega(-1)^(f_R+F_R)":(-1,1,-1,1)}
NAME = {(0,1,0,0):"V8: graviton/dilaton only (pure tension)", (1,0,0,0):"O8: tachyon only (no tension, no charge)",
        (0,0,0,-1):"-C8: RR only (pure charge)", (0,0,-1,0):"-S8: RR only (pure charge)",
        (0,0,0,1):"C8: RR only (pure charge)", (0,0,1,0):"S8: RR only (pure charge)"}
KIND = lambda t: "tension" if t[1] else ("tachyon" if t[0] else "charge")
P("4. tree-channel content of the four Klein bottles of type 0B, and of the same with the reflection of six coordinates")
P("   (the reflection acts as +-i on Ramond ground states, so in Tr(Omega R ...) the Ramond characters change sign)")
rows = []
for k,eps in KB.items():
    t9 = tuple(tree(eps)); epsR = (eps[0],eps[1],-eps[2],-eps[3]); t3 = tuple(tree(epsR))
    assert sum(abs(x) for x in t9)==1 and sum(abs(x) for x in t3)==1
    keeps_tachyon = eps[0] > 0
    rows.append((k,KIND(t9),KIND(t3),keeps_tachyon))
    P("   %-22s nine-plane: %-44s three-plane: %s" % (k,NAME[t9],NAME[t3]))
P("   check against the literature: Omega(-1)^f_R gives charge/charge (Blumenhagen-Kumar: RR 10-form and 4-form tadpoles, no NS tadpole):",
  [r for r in rows if r[0]=="Omega(-1)^f_R"][0][1:3] == ("charge","charge"))

# numerical check of the theta-function statements used above
def f(q):
    f1 = q**(1/12)*math.prod(1-q**(2*n) for n in range(1,400))
    f2 = math.sqrt(2)*q**(1/12)*math.prod(1+q**(2*n) for n in range(1,400))
    f3 = q**(-1/24)*math.prod(1+q**(2*n-1) for n in range(1,400))
    f4 = q**(-1/24)*math.prod(1-q**(2*n-1) for n in range(1,400))
    return f1,f2,f3,f4
t = 0.83; a = f(math.exp(-math.pi*t)); b = f(math.exp(-math.pi/t))
P("   f3(1/t)=f3(t): %.2e   f2(1/t)=f4(t): %.2e   f1(1/t)=sqrt(t) f1(t): %.2e   f3^8-f4^8-f2^8: %.2e"
  % (abs(b[2]-a[2]), abs(b[1]-a[3]), abs(b[0]-math.sqrt(t)*a[0]), abs(a[2]**8-a[3]**8-a[1]**8)/a[2]**8))

# ---------- 5. the two conditions of the series: A9 = 0 and A3 < 0 ----------
P("5. type 0B on T6/Z2 with nine- and three-planes: smallest disk-level tension in each sector")
P("   (pure tension plane: -1 with the sign of the standard model, cancellable by branes; tachyon-only: 0; pure charge: +1)")
val = {"tension":-1, "tachyon":0, "charge":+1}
for k,k9,k3,tach in rows:
    A9, A3 = val[k9], val[k3]
    P("   %-22s A9_min=%+d  A3_min=%+d   A9 can vanish: %-5s  A3<0 possible: %-5s  bulk tachyon kept by the projection: %s"
      % (k,A9,A3,A9<=0,A3<0,tach))
both = [r for r in rows if val[r[1]]<=0 and val[r[2]]<0]
P("   projections with A9=0 possible and A3<0:", [r[0] for r in both], "| of these without bulk tachyon:", [r[0] for r in both if not r[3]])

open(__file__.replace(".py","_cikti.txt"),"w").write("\n".join(out)+"\n")
