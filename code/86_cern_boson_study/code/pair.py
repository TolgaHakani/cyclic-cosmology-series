"""Two-spin analogy only. No ATLAS or CMS events enter these checks."""
from pathlib import Path
from fractions import Fraction as F
import csv
import numpy as np
I=np.eye(2)
X=np.array([[0.,1.],[1.,0.]])
Z=np.diag([1.,-1.])
def state(s,k):
    r=np.zeros((4,4));r[0,0]=r[3,3]=.5;r[0,3]=r[3,0]=float(s*k)/2
    return r
def run():
    rows=[]
    for i in range(101):
        k=F(i,100)
        for s in (-1,1):
            r=state(s,k); t=r.reshape(2,2,2,2)
            assert np.linalg.eigvalsh(r).min()>-1e-14 and np.isclose(np.trace(r),1)
            assert all(np.allclose(a,I/2) for a in [np.trace(t,axis1=0,axis2=2),np.trace(t,axis1=1,axis2=3)])
            pt=t.transpose((0,3,2,1)).reshape((4,4))
            assert np.allclose(np.linalg.eigvalsh(pt),[-float(k)/2,float(k)/2,.5,.5])
            assert np.allclose([np.trace(r@np.kron(B,B)) for B in (X,Z)],[float(s*k),1])
            avg=(r+state(-s,k))/2
            assert np.allclose(avg,np.diag([.5,0,0,.5]))
            rows.append([k,s,s*k,1,-k/2])
    out=Path(__file__).resolve().parents[1]/'results'
    out.mkdir(exist_ok=True)
    with (out/'spin_pair.csv').open('w',newline='') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow(['kappa','s','correlation_XX','correlation_ZZ','min_eigenvalue_PT']);w.writerows(rows)
    print('202 toy pair states, two marginals and partial transpose verified.')
if __name__=='__main__':run()
