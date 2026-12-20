"""TH-kubit. Contrast under a fixed labelled binary detector E.
Numerical cross-checks of the analytic result. No measured data.
"""
import numpy as np
from pathlib import Path
import csv
from itertools import product
from numpy.linalg import eigvalsh, norm, eigh
root=Path(__file__).resolve().parent
I=np.eye(2)
X=np.array([[0.,1.],[1.,0.]])
Y=np.array([[0.,-1j],[1j,0.]])
Z=np.diag([1.,-1.])
v=np.ones(2)/np.sqrt(2)
us=np.arange(601)/600
def rho(sign):
    a=v*np.exp(-.5j*sign*np.pi*us[:,None]*np.diag(Z))
    return np.einsum("ni,nj->nij",a,a.conj())
plus,minus=rho(1),rho(-1)
assert np.allclose(minus,X@plus@X)
delta=plus-minus
D=np.abs(eigvalsh(delta)).sum(axis=1)/2
assert np.max(abs(D-np.sin(np.pi*us)))<1e-13
def contrast(M):
    return abs(np.trace(M@delta,axis1=1,axis2=2))
def asym(M):return norm(M-X@M@X,2)
def fmt(v):return f"{abs(v) if abs(v)<5.e-13 else v:.10f}"
errs=[]
with (root/'contrast.csv').open('w',newline='') as f:
    out=csv.writer(f,lineterminator='\n')
    out.writerow(['t_over_tau','r','D','optimal_contrast','computed_contrast','equal_prior_success'])
    for r in [0,.25,.5,.75,1.]:
        E=.5*(I+r*Y)
        assert abs(asym(E)-r)<1.e-14
        c=contrast(E)
        errs.append(max(abs(c-r*D)))
        for u,d,w in zip(us,D,c):
            out.writerow(list(map(fmt,[u,r,d,r*d,w,(1+w)/2])))
        print('r, midpoint maximum, midpoint success, final maximum',*map(fmt,[r,c[300],(1+c[300])/2,c[-1]]))
# Negative control. The same asymmetry norm in the wrong direction is insufficient.
assert asym((I+Z)/2)==1 and max(contrast((I+Z)/2))<1.e-14
# grid of valid effects E=(aI+b.X)/2 with biased, sharp and unsharp examples
count=0
for i,j,k in product(range(-4,5),repeat=3):
    b=(i*X+j*Y+k*Z)/4
    for a in (.5,1,1.5):
        E=(a*I+b)/2
        vals=eigvalsh(E)
        if min(vals)<-1.e-12 or max(vals)>1+1.e-12:continue
        c=contrast(E)
        assert max(c-asym(E)*D)<1.e-12
        count+=1
print("valid detector settings, setting-time pairs, violations",count,count*len(us),0)
# General identity for U^2=I, including states with unequal rank and zero eigenvalues of Delta
rng=np.random.default_rng(91001)
cases=0
for d in (2,3,4,5):
    U=np.diag([1 if j%2 else -1 for j in range(d)])
    for n in range(64):
        A=rng.standard_normal((d,1+n%d))+1j*rng.standard_normal((d,1+n%d))
        q=A@A.conj().T
        q/=np.trace(q)
        diff=q-U@q@U
        ev,V=eigh(diff)
        sig=(V*np.where(abs(ev)<1.e-12,0,np.sign(ev)))@V.conj().T
        for r in (0,.25,.5,.75,1.):
            M=.5*(np.eye(d)+r*sig)
            assert eigvalsh(M).min()>-1e-12 and eigvalsh(M).max()<1+1e-12
            assert norm(M-U@M@U,2)<=r+1.e-11
            errs.append(abs(np.trace(M@diff)-.5*r*np.abs(ev).sum()))
            cases+=1
print("supplementary attainable-bound checks, dimensions 2 through 5",cases)
assert max(errs)<1.e-11
print("All checks passed; maximum absolute error below 1e-11")
# Apply the same theorem to the immediate/smooth onset pair.
# At each preselected time U reflects about the bisecting equatorial axis.
ta=np.pi*us
tb=np.pi*(2*us**2-us**3)
mid=(ta+tb)*.5
def eq_axis(v):return np.cos(v)[:,None,None]*X+np.sin(v)[:,None,None]*Y
stateA,stateB=[(I+eq_axis(v))/2 for v in (ta,tb)]
refl=eq_axis(mid)
sensitive=eq_axis(mid+np.pi/2)
assert np.max(abs(refl@stateA@refl-stateB))<1.e-12
assert np.max(abs(refl@refl-I))<1.e-12
with (root/'onset_contrast.csv').open('w',newline='') as f:
    out=csv.writer(f,lineterminator='\n')
    out.writerow(['t_over_tau','r','bisector_radians','D','optimal_contrast','computed_contrast'])
    distance=abs(np.sin(.5*(ta-tb)))
    for r in (0.,.25,.5,.75,1.):
        effect=(I+r*sensitive)/2
        c=abs(np.trace(effect@(stateA-stateB),axis1=1,axis2=2))
        assert np.max(abs(c-r*distance))<1.e-12
        assert np.max(abs(np.linalg.norm(effect-refl@effect@refl,ord=2,axis=(1,2))-r))<1.e-12
        if r>0:assert np.argmax(c)==200
        for t,phi,d,m in zip(us,mid,distance,c):
            out.writerow(list(map(fmt,[t,r,phi,d,r*d,m])))
print('A/B onset checks: 601 times x 5 sensitivities; maximum contrast error below 1e-12')
# Section 20.2, Table 11 and Eq. (34). Check both the conditional and the
# pooled probabilities, then all 11 x 11 binary reporting channels on a grid.
# plus and minus are the state paths generated from the two signed unitaries.
n_report = 0
for name,axis,mid_pair in [('X',X,[.5,.5]),('Y',Y,[1.,0.]),('Z',Z,[.5,.5])]:
    M = (I+axis)/2
    # Columns correspond to the true '+' and '-' rotations.
    prob = np.column_stack([np.trace(M@path,axis1=1,axis2=2).real
                            for path in (plus,minus)])
    assert np.max(abs(prob[300]-mid_pair))<1e-13
    assert abs(np.mean(prob[300])-.5)<1e-13
    gap = abs(prob[:,0]-prob[:,1])
    if name == 'Y':
        assert max(abs(gap-D))<1e-13
    else:
        assert max(gap)<1e-13
    print('Table 11',name,'p+ p- pooled contrast',*map(fmt,[*prob[300],np.mean(prob[300]),gap[300]]))
    for a,b in product(np.linspace(0,1,11),repeat=2):
        # Evaluate the composed effect on the initial pair independently.
        N = a*M + b*(I-M)
        q = np.column_stack([np.trace(N@path,axis1=1,axis2=2).real
                             for path in (plus,minus)])
        assert np.max(abs(q-(b+(a-b)*prob)))<1e-13
        diff=abs(q[:,0]-q[:,1])
        assert max(abs(diff-abs(a-b)*gap))<1e-13
        assert max(diff-gap)<1e-13 and max(diff-asym(M)*D)<1e-13
        n_report+=len(diff)
assert n_report==218163
print('Eq. (34): axis-time-channel triples, violations',n_report,0)
