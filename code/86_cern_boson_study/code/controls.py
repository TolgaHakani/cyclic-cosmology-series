"""Separable two-qutrit control and fresh independent sign control.
Local labels 0,1,2 are basis indices. Y is the binary parity reading.
"""
from pathlib import Path
import csv
from itertools import product
import numpy as np

def close(x, y):
    assert np.allclose(x, y, atol=1.e-13, rtol=0), (x, y)

def projector(a, b):
    v = np.eye(9)[3*a+b]
    return np.outer(v, v)

SIGNS = (1, -1)
base = {1: (projector(0,0)+projector(1,1))/2,
        -1: (projector(0,1)+projector(1,0))/2}
# Different bits read minus. Assign all unused basis vectors to plus.
effects = {-1: 2*base[-1], 1: np.eye(9)-2*base[-1]}

def rates(joint):
    # joint[s,y] is the probability of target sign s and reading y.
    close(sum(joint.values()), 1.)
    def correct(f):
        return sum(p for (s,y),p in joint.items() if (8-f+3*y>0)==(8-f+3*s>0))
    a = np.mean([correct(f) for f in (6,7,9,10)])
    b = np.mean([correct(f) for f in (4,12)])
    return a, b, (a+b)/2

def evaluate(u):
    states = {s: ((1+u)*base[s]+(1-u)*base[-s])/2 for s in SIGNS}
    errors, neg, marginal, law = [], [], [], {}
    for s, r in states.items():
        assert np.linalg.eigvalsh(r).min() >= -1e-13
        errors.append(abs(np.trace(r)-1))
        tensor = r.reshape(3,3,3,3)
        for i,j in ((0,2),(1,3)):
            rho = np.trace(tensor, axis1=i, axis2=j)
            marginal.append(np.max(abs(rho-np.diag([.5,.5,0.]))))
        pt = tensor.transpose(0,3,2,1).reshape(9,9)
        neg.append(np.maximum(-np.linalg.eigvalsh(pt),0).sum())
        for y in SIGNS:
            law[s,y] = np.trace(r@effects[y])
        close(law[s,1]+law[s,-1], 1.)
    close([max(errors), max(neg), max(marginal)], [0,0,0])
    t = np.abs(np.linalg.eigvalsh(states[1]-states[-1])).sum()/2
    tv = sum(abs(law[1,y]-law[-1,y]) for y in SIGNS)/2
    close([t,tv], [u,u])
    shared = {(s,y): .5*law[s,y] for s,y in product(SIGNS,repeat=2)}
    # Marginalize the encoded sign, then choose a new balanced target sign.
    fresh = {(new,y): .5*sum(.5*law[s,y] for s in SIGNS)
             for new,y in product(SIGNS, repeat=2)}
    a,b,w = rates(shared)
    ap,bp,wp = rates(fresh)
    close([a,b,w,ap,bp,wp], [(1+u)/2,1,(3+u)/4,.5,1,.75])
    return [u,max(errors),max(neg),max(marginal),t,tv,a,b,w,ap,bp,wp]

def run():
    out = Path(__file__).resolve().parents[1]/'results'/'controls.csv'
    rows = [evaluate(u) for u in (0.,.19*np.sqrt(4*.53*.47),.5,1.)]
    with out.open('w',newline='') as f:
        writer = csv.writer(f,lineterminator='\n')
        writer.writerow('u max_trace_error max_PT_negativity max_marginal_error t TV_Y A B W fresh_A fresh_B fresh_W'.split())
        writer.writerows([[format(x,'.12g') for x in row] for row in rows])
    print('Verified separable and fresh-sign controls at four strengths.')

if __name__=='__main__':
    run()
