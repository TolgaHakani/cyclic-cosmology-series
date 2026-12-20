"""Single qubit from t=0, no negative times. Exact states versus direct integration.
A closed-system test of identifiability, not a test of the origin of quantum theory.
"""
import numpy as np, csv
from scipy.integrate import solve_ivp
from pathlib import Path
here=Path(__file__).resolve().parent
Z=np.diag([1.,-1.])
p0=np.array([1.,1.],complex)/np.sqrt(2)
u=np.arange(601)/600
def state(t):
    ket=p0*np.exp(-.5j*np.diag(Z)*t)
    return np.outer(ket,ket.conj())
def run(f):
    r=solve_ivp(lambda t,p:-.5j*np.pi*f(t)*(Z@p),[0,1],p0,t_eval=u,method='DOP853',rtol=2e-13,atol=1e-15)
    assert r.success
    return np.einsum('in,jn->nij',r.y,r.y.conj())
A=run(lambda t:1.)
B=run(lambda t:4*t-3*t*t)
C=run(lambda t:t)
rows=[];err=0.
for i,t in enumerate(u):
    a,b,c=[state(np.pi*r) for r in (t,2*t*t-t**3,.5*t*t)]
    for x,y in zip((a,b,c),(A[i],B[i],C[i])):
        err=max(err,float(np.max(abs(x-y))))
    for label,other,num,phase in [('B',b,B[i],np.pi*t*(1-t)**2),('C',c,C[i],np.pi*t*(1-t/2))]:
        D=abs(np.sin(phase/2))
        vals,V=np.linalg.eigh(a-other)
        np.testing.assert_allclose(vals,[-D,D],atol=1e-13,rtol=0)
        err=max(err,abs(D-.5*np.linalg.norm(A[i]-num,ord='nuc')))
        M=np.outer(V[:,-1],V[:,-1].conj())
        px=np.trace(M@a).real;py=np.trace(M@other).real
        assert abs(px-py-D)<1.e-13
        rows.append([label,t,D,(1+D)/2])
assert err<1.e-10
with (here/'distance.csv').open('w',newline='') as f:
    w=csv.writer(f,lineterminator='\n')
    w.writerow(['other','u','trace_distance','optimal_equal_prior_accuracy'])
    for r in rows:w.writerow([r[0],*[f'{v:.10f}' for v in r[1:]]])
for label in ('B','C'):
    rs=[r for r in rows if r[0]==label]
    best=max(rs,key=lambda r:r[2])
    print(label,'u_max, D_max, P_max, D_end',*(f'{v:.10f}' for v in [*best[1:],rs[-1][2]]))
    assert abs(best[1]-(1/3 if label=='B' else 1))<1.e-14
print(len(u),'time samples; matrix, integration and trace distance errors < 1e-10')
print('Maximum numerical discrepancy',err,file=__import__('sys').stderr)
