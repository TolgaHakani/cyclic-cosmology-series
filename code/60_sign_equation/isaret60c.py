# isaret60c.py -- type 0B on T6/Z2 with nine- and three-planes: all projections and all lifts of the reflection
#
# Klein bottle of a projection X:  K = (1/2) sum eps_i chi_i, chi = (O8,V8,S8,C8), tree channel = S.eps.
# Lifts of the reflection R of six coordinates, as they enter Tr(Omega_X h ...) on left-right symmetric states:
#   R           : (+-i)^2 = -1 on Ramond ground states            -> flips (s,c)
#   (-1)^F_L    : space-time fermion number of the left movers    -> flips (s,c)
#   (-1)^f_L    : world-sheet fermion number of the left movers   -> flips (o,s) in the labelling used here
#                 (C8 carries positive world-sheet parity in the NAME table; interchanging S8 and C8 globally
#                  gives the other common convention and changes no classification)
from fractions import Fraction as Fr
out = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s); out.append(s)
S = [[1,1,1,1],[1,1,-1,-1],[1,-1,1,-1],[1,-1,-1,1]]
tree = lambda eps: tuple(Fr(sum(S[i][j]*eps[i] for i in range(4)),4) for j in range(4))
SEC = "OVSC"; KIND = {"O":"tachyon","V":"tension","S":"charge","C":"charge"}

# 1. which Klein bottles are admissible, and which keep the tachyon
P("1. the eight Klein bottles that keep the graviton (eps_V = +1)")
ADM = {}
for o in (1,-1):
    for s in (1,-1):
        for c in (1,-1):
            eps = (o,1,s,c); t = tree(eps); single = sorted(abs(x) for x in t) == [0,0,0,1]
            sec = SEC[[abs(x) for x in t].index(1)] if single else "-"
            P("   eps(O,V,S,C)=%-16s tree channel=%-28s one sector: %-5s couples to: %-8s keeps tachyon: %s"
              % (eps, tuple(str(x) for x in t), single, KIND.get(sec,"-"), o>0))
            if single: ADM[eps] = sec
P("   admissible (one sector, unit coefficient):", len(ADM), "| pure tension:", [e for e,s in ADM.items() if s=="V"],
  "| every pure-tension Klein bottle keeps the tachyon:", all(e[0]>0 for e,s in ADM.items() if s=="V"))

# 2. sixteen cases: projection x lift
NAME = {(1,1,-1,-1):"Omega", (1,1,1,1):"Omega(-1)^F_R", (-1,1,1,-1):"Omega(-1)^f_R", (-1,1,-1,1):"Omega(-1)^(f_R+F_R)"}
LIFT = {"R":(1,1,-1,-1), "R(-1)^F_L":(1,1,1,1), "R(-1)^f_L":(-1,1,1,-1), "R(-1)^(F_L+f_L)":(-1,1,-1,1)}   # sign pattern applied to eps
val = {"tension":-1, "tachyon":0, "charge":1}
P("2. nine-plane from Omega_X, three-plane from Omega_X h; A_min: -1 pure (negative) tension, 0 tachyon-only, +1 pure charge")
rows = []
for eps,nm in NAME.items():
    for hn,pat in LIFT.items():
        e3 = tuple(a*b for a,b in zip(eps,pat)); k9 = KIND[ADM[eps]]; k3 = KIND[ADM[e3]]
        same = ADM[eps] == ADM[e3]                       # same closed-string sector: necessary, not sufficient, for an O9-O3 exchange (overlap not computed)
        zero_mode = eps[0] > 0 and "f_L" not in hn       # tachyon zero mode invariant under Omega_X and under h
        rows.append((nm,hn,k9,k3,same,zero_mode))
        P("   %-20s h=%-17s O9: %-8s O3: %-8s A9_min=%+d A3_min=%+d  O9-O3 sector: %-11s tachyon zero mode kept: %s"
          % (nm,hn,k9,k3,val[k9],val[k3],"same sector" if same else "different",zero_mode))
cand = [r for r in rows if val[r[2]] <= 0 and val[r[3]] < 0]
P("   cases with A9=0 possible and A3<0:", [(r[0],r[1]) for r in cand])
P("   in all of them the tachyon zero mode is kept:", all(r[5] for r in cand))
neg3 = [r for r in rows if val[r[3]] < 0 and not r[5]]
P("   cases with A3<0 and no tachyon zero mode:", [(r[0],r[1],"A9_min=%+d"%val[r[2]]) for r in neg3])

# 3. T-duality of all six directions exchanges the two sectors: Omega_X <-> Omega_X R (-1)^F_L, which leaves eps unchanged
P("3. T-duality check: the pair (O9,O3) of [Omega(-1)^F_R, h=R] is the mirror of [Omega, h=R]:",
  [r[2:4] for r in rows if r[0]=="Omega(-1)^F_R" and r[1]=="R"][0] == tuple(reversed([r[2:4] for r in rows if r[0]=="Omega" and r[1]=="R"][0])))

# 4. twisted sector: ground-state energy of the NS sector with six twisted directions
E = Fr(-1,2) + 6*(Fr(1,16)+Fr(1,16))
P("4. twisted NS ground state: E0 = -1/2 + 6(1/16+1/16) =", E, "-> massive, no twisted tachyon (Blumenhagen-Kumar Table 1: twisted NS-NS massive)")

# 5. the exponents are tied to the frame.  4D Einstein-frame potential of a p-plane in string units: V ~ rho g^4 / V6^2,
#    rho = R^(p-3)/g.  Variables of the frame: s = R^6/g, t = R^2/g, so s^-n t^-m = g^(n+m) R^(-6n-2m).
def nm(ag,aR):            # V ~ g^ag R^aR  ->  (n,m)
    n = Fr(-aR - 2*ag,4); m = ag - n; return n,m
V9 = (3,-6); V3 = (3,-12)
P("5. frame variables: O9 ->", tuple(str(x) for x in nm(*V9)), "  O3 ->", tuple(str(x) for x in nm(*V3)))
# T-dual frame: g' = g/R^6, R' = 1/R.  A three-plane of the dual frame, V ~ g'^3 R'^-12, in the original variables:
ag, aR = 3, -18 + 12
P("   three-plane of the T-dual frame written in the original variables: V ~ g^%d R^%d -> (n,m) = %s  (the nine-plane of the original frame)"
  % (ag,aR,tuple(str(x) for x in nm(ag,aR))))
open(__file__.replace(".py","_cikti.txt"),"w").write("\n".join(out)+"\n")
