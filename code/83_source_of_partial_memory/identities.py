"""Exact checks complementary to the Monte Carlo examples."""
from fractions import Fraction as Fr
from tools83 import save

# Common-cause and transmission joint laws on a circle with 8 directions.
# P is the one-step kernel. Joint law at gap ell is P**ell / m.
m=8
for r in [Fr(0),Fr(2,3),Fr(1)]:
    P=[[(1-r)/m+r*int((i-j)%(m//2)==0)/2 for j in range(m)] for i in range(m)]
    joint=[[Fr(int(i==j),m) for j in range(m)] for i in range(m)]
    for ell in range(1,11):
        joint=[[sum(joint[i][h]*P[h][j] for h in range(m)) for j in range(m)] for i in range(m)]
        for i in range(m):
            for j in range(m):
                one_axis=Fr(int((i-j)%(m//2)==0),2*m)
                simultaneous=r**ell*one_axis+(1-r**ell)/m**2
                assert joint[i][j]==simultaneous

# Recover correlations from equal-weight fourth moments. Include a mixture of
# two geometrically retaining sources chosen once per history.
rows=[]
for model in ('single','mixture'):
    def rho(d):
        x=Fr(4,5)**d
        return x if model=='single' else (x+Fr(1,5)**d)/2
    D=[Fr(0)]
    for n in range(1,51):
        e4=n*Fr(3,8)+6*sum((n-d)*(Fr(1,4)+rho(d)/8) for d in range(1,n))
        K=e4/Fr(n*n,4)
        D.append((n*n*(K-3)+Fr(3*n,2))/3)
    for d in (1,2,4,10,25,49):
        est=D[d+1]-2*D[d]+D[d-1]
        assert est==rho(d)
        rows.append([model,d,float(rho(d)),float(est)])
save('inversion','model lag rho recovered',rows)

# Higher-level likelihood bound, with exact arithmetic including L=0.
for i in range(11):
    for j in range(1,10):
        u,v=Fr(i,10),Fr(j,10)
        endpoints=(u/v,(1-u)/(1-v))
        for L in (0,Fr(1,100),1,50,10000):
            f=(L*u+1-u)/(L*v+1-v)
            assert min(endpoints)<=f<=max(endpoints)
            if i==j: assert f==1
