"""Enumerate deterministic equivariant maps. Compare signed qubit generators.
No random sampling. Numerical integration uses dimensionless u=t/tau.
"""
from itertools import permutations, product
import numpy as np
from scipy.integrate import solve_ivp
from pathlib import Path
import csv
print("labels,unmarked_maps,unmarked_equivariant,marked_maps,marked_equivariant")
for n in range(2,6):
    outcomes=range(n)
    G=list(permutations(outcomes))
    fixed=[a for a in outcomes if all(g[a]==a for g in G)]
    equiv=[f for f in product(outcomes,repeat=n) if all(f[g[j]]==g[f[j]] for g in G for j in outcomes)]
    assert fixed==[]
    assert equiv==([(0,1),(1,0)] if n==2 else [tuple(outcomes)])
    print(n,n,len(fixed),n**n,len(equiv),sep=",")
X=np.array([[0,1],[1,0]],complex)
Y=np.array([[0,-1j],[1j,0]],complex)
Z=np.diag([1.,-1.])
v=np.array([1.,1.],complex)/np.sqrt(2)
rho=np.outer(v,v.conj())
assert np.array_equal(X@Z@X,-Z)
assert np.array_equal(X@rho@X,rho)
u=np.arange(601)/600
def propagate(sign):
    sol=solve_ivp(lambda t,v:-.5j*np.pi*sign*(Z@v),(0,1),v,t_eval=u,method="DOP853",rtol=2e-13,atol=1e-15)
    assert sol.success
    return np.einsum("in,jn->nij",sol.y,sol.y.conj())
a,b=propagate(1),propagate(-1)
def mean(op,r):return np.trace(op@r,axis1=1,axis2=2).real
num=.5*np.sum(abs(np.linalg.eigvalsh(a-b)),axis=1)
theory=abs(np.sin(np.pi*u))
ya,yb=mean(Y,a),mean(Y,b)
err=max(np.max(abs(x)) for x in (num-theory,ya-theory,yb+theory,b-X@a@X,mean(X,a)-np.cos(np.pi*u),mean(X,b)-np.cos(np.pi*u)))
assert err<1e-10
assert np.argmax(num)==300
print("u,trace_distance,mean_Y_plus,mean_Y_minus")
with Path(__file__).with_name("signed.csv").open("w",newline="") as f:
    writer=csv.writer(f,lineterminator="\n")
    writer.writerow(["u","D_theory","D_numerical","Y_plus","Y_minus"])
    def fmt(x):return f"{(x if abs(x)>5e-11 else 0.):.9f}"
    for i,t in enumerate(u):
        row=[fmt(z) for z in [t,theory[i],num[i],ya[i],yb[i]]]
        writer.writerow(row)
        if i in (0,150,300,450,600):print(",".join(row[:1]+row[2:]))
print("601 time points; maximum absolute error below 1e-10")
print("Maximum numerical discrepancy",err,file=__import__('sys').stderr)
