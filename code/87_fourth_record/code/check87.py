"""Exact Fourier checks of the entire state, not only a choice of measurement."""
from pathlib import Path
from fractions import Fraction as F
from itertools import combinations,product
from functools import lru_cache
import csv
D=Path(__file__).resolve().parents[1]/'results'
D.mkdir(exist_ok=True)
def save(name,header,rows):
    with (D/(name+'.csv')).open('w',newline='') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow(header.split());w.writerows(rows)
def fs(x): return '%.12g'%float(x)
@lru_cache(maxsize=100000)
def char(t,k,s,q):
    # Conditional on the shared frequency, the step increments have
    # a point mass at omega and a uniform component. Negative exponents allowed.
    if sum(k)!=0:return F(0)
    power=sum((b-a) for j,(a,b) in enumerate(zip(t,t[1:])) if sum(k[j+1:]))
    return s**power*q**abs(sum(x*y for x,y in zip(t,k)))
def rho(t,s,q,v):
    bits=list(product([0,1],repeat=len(t)))
    op={}
    for a,b in product(bits,repeat=2):
        k=tuple(x-y for x,y in zip(a,b))
        op[a,b]=v**sum(map(abs,k))*char(t,k,s,q)/len(bits)
    assert sum(op[x,x] for x in bits)==1 and all(op[a,b]==op[b,a] for a,b in op)
    return op
def spin(op,settings):
    # Tr(rho P). Each X/Y flips the bit; Y|b> = i(-1)^b |1-b>.
    y=[i for i,k in enumerate(settings) if k=='Y']
    assert len(y)%2==0
    return (-1)**(len(y)//2)*sum(c*(-1)**sum(a[i] for i in y)
        for (a,b),c in op.items() if all(x!=z for x,z in zip(a,b)))
def run():
    r=F(4,5); nu=F(1); ss=(r,F(9,10),F(1))
    rows=[]
    for n in [1,2,3]:
        count=0
        for t in combinations(range(9),n):
            op=[rho(t,s,r/s,nu) for s in ss]
            assert op[0]==op[1]==op[2]
            count+=1
        rows.append([n,count,2**(2*n),0])
    save('states','copies distinct_time_sets entries_per_matrix max_entry_difference',rows)
    rows=[]
    for s,v,d in product(ss,(F(1),F(4,5)),(1,2,3,4,8)):
        q=r/s
        A=spin(rho((0,d),s,q,v),'XX')
        op=rho((0,d,2*d,3*d),s,q,v)
        u,w,x,y=[spin(op,word) for word in ('YXYX','YXXY','XXXX','YYXX')]
        Dd=u-w;B=x+y
        assert A==v*v*r**d/2
        assert Dd==v**4*(s**(2*d)-r**(2*d))/4
        assert B==v**4*(s**(2*d)+r**(2*d))/4
        G=(B+Dd)/(B-Dd)
        assert G==1+Dd/(A*A)==q**(-2*d)
        # Matrix element divided by the known preparation factor v^4/16.
        echo=rho((0,d,d,2*d),s,q,v)[(1,0,0,1),(0,1,1,0)]*16/v**4
        double=rho((0,0,d,d),s,q,v)[(1,1,0,0),(0,0,1,1)]*16/v**4
        assert echo==s**(2*d) and double==s**d*q**(2*d)
        rows.append([fs(z) for z in (r,s,q,v,d,A,u,w,x,y,Dd,B,F(1,2)+Dd/4,G,echo,double)])
    save('four','r s q v d A YXYX YXXY XXXX YYXX D B p_positive G phase_echo phase_double',rows)
    # A calibrated selection of visible histories and an unobserved gain mixture.
    # Each tuple is (probability, retention, visibility squared).
    models={
        'fixed':[(F(1),F(1),F(1))],
        'mixture':[(F(1,2),r,F(1)),(F(1,2),F(1),F(1))],
        'fixed_dim':[(F(1),F(1),F(1,2))],
        'mixture_blackout':[(F(1,4),s,z) for s,z in product([r,F(1)],[F(0),F(1)])],
        'visible_subset':[(F(1,2),r,F(0)),(F(1,2),F(1),F(1))]
    }
    summary=[];results={}
    for label,dist in models.items():
        def moment(d):
            A=B=Dd=F(0)
            for p,s,v2 in dist:
                q=r/s
                A+=p*v2*spin(rho((0,d),s,q,F(1)),'XX')
                op=rho((0,d,2*d,3*d),s,q,F(1))
                Dd+=p*v2**2*(spin(op,'YXYX')-spin(op,'YXXY'))
                B+=p*v2**2*(spin(op,'XXXX')+spin(op,'YYXX'))
            Fd=1+Dd/A**2;G=(B+Dd)/(B-Dd)
            assert G==sum(p*z*z*(s/r)**(2*d) for p,s,z in dist)/sum(p*z*z for p,s,z in dist)
            return A,Dd,B,Fd,G
        for d in [1,2,4]:
            A,Dd,B,Fd,G=moment(d);_,_,_,F2,G2=moment(2*d)
            K=G2-G**2
            var=sum(p*z*z*((s/r)**(2*d)-G)**2 for p,s,z in dist)/sum(p*z*z for p,s,z in dist)
            assert K==var and K>=0
            results[label,d]=A,Dd,B
            summary.append([label]+[fs(z) for z in (d,A,Dd,B,Fd,G,F2-Fd**2,K)])
    for d in [1,2,4]:
        assert results['mixture_blackout',d][:2]==results['fixed_dim',d][:2]
        assert results['mixture_blackout',d][2]!=results['fixed_dim',d][2]
    save('mixtures','model d A D B F G F_gap G_gap',summary)
    print('All density matrices through three copies agree on 129 time selections.')
    print('30 four-copy checks and 15 gain/retention checks passed exactly.')
if __name__=='__main__':run()
