"""A deliberately encoded sign in a spin-1 pair. This is NOT a fit to events.
f_L and C_parallel are benchmarks, from Table 3 (last pair of rows),
CMS-PAS-HIG-25-011. The label s, dephasing factor and readout operators
are controlled model inputs. The two labels are not two observed cohorts.
"""
from pathlib import Path
import csv
from itertools import product
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
OUT=ROOT/'results';OUT.mkdir(exist_ok=True)
def read(name):
    with (ROOT/'data'/name).open() as f:return list(csv.DictReader(f))
def save(name,cols,items):
    with (OUT/(name+'.csv')).open('w',newline='') as f:
        w=csv.writer(f,lineterminator='\n');w.writerow(cols.split())
        for row in items:w.writerow([format(x,'.12g') if isinstance(x,(float,np.floating)) else x for x in row])
def close(a,b):
    assert np.allclose(a,b,atol=3.e-13,rtol=1.e-13),(a,b)
def trace_dist(a,b):
    return np.abs(np.linalg.eigvalsh(a-b)).sum()/2

# Local basis (+,0,-). The transverse sign is a convention.
vec=np.eye(3)
L=np.kron(vec[1],vec[1])
P=(np.kron(vec[0],vec[0])+np.kron(vec[2],vec[2]))/np.sqrt(2)
cross=np.outer(L,P)+np.outer(P,L)
jx=np.array([[0.,1,0],[1,0,1],[0,1,0]])/np.sqrt(2)
jx2=np.kron(jx,jx)
Q=jx2@jx2
# For joint ideal and Jx-product readouts, order '+ tag', '- tag', inconclusive.
def proj(v):return np.outer(v,v)
full=[proj((L-P)/np.sqrt(2)),proj((L+P)/np.sqrt(2)),np.eye(9)-proj(L)-proj(P)]
local=[(Q-jx2)/2,(Q+jx2)/2,np.eye(9)-Q]
for settings in (full,local):
    close(sum(settings),np.eye(9))
    for E in settings:assert min(np.linalg.eigvalsh(E))>-1e-14

def matrices(f,c,ret):
    diag=f*proj(L)+(1-f)*proj(P)
    alpha=c*np.sqrt(f*(1-f))
    # Mixture of identity and a phase flip on the local |0> component.
    D=np.kron(np.diag([1.,-1.,1.]),np.eye(3))
    out=[]
    for s in [1,-1]:
        pure_encoding=diag-s*alpha*cross
        r=(1+ret)/2*pure_encoding+(1-ret)/2*(D@pure_encoding@D)
        close(r,diag-s*ret*alpha*cross)
        close(np.trace(r),1.)
        assert np.linalg.eigvalsh(r).min()>=-1e-13
        t=r.reshape(3,3,3,3)
        for u,v in ((0,2),(1,3)):
            close(np.trace(t,axis1=u,axis2=v),np.diag([(1-f)/2,f,(1-f)/2]))
        pt=t.transpose((0,3,2,1)).reshape(9,9)
        neg=(np.abs(np.linalg.eigvalsh(pt)).sum()-1)/2
        close(neg,(1-f)/2+np.sqrt(2)*ret*abs(alpha))
        close(np.trace(r@jx2),-s*np.sqrt(2)*ret*alpha)
        out.append(r)
    close(trace_dist(*out),2*abs(alpha)*ret)
    return out

def eval_card(d):
    # d[s,z] is conditional on the sign. Guessing and payoff maximization
    # are optimized separately for the preselected classical readout.
    tv=np.abs(d[0]-d[1]).sum()/2
    A=B=V=0.
    for f in (4,6,7,9,10,12):
        score=np.array([11-f,5-f])
        weighted=d*score[:,None]/2
        total=np.maximum(0,weighted.sum(axis=0)).sum()
        accuracy=np.maximum((d*(score[:,None]>0)).sum(axis=0),(d*(score[:,None]<0)).sum(axis=0)).sum()/2
        if f in (4,12):B+=accuracy/2
        else:A+=accuracy/4;V+=total/4
    close(A,(1+tv)/2);close(B,1.)
    return tv,A,B,(A+B)/2,V

def run():
    old=read('new_blocks.csv')
    assert len(old)==128 and all(int(x['m'])!=2 for x in old)
    # Confirm complete non-identifiability from the old design for both signs.
    for x in old:
        for s in (-1,1):
            assert 4*int(x['m'])-int(x['f'])+3*s*(int(x['m'])==2)==int(x['diff'])
    results=[];sweep=[];bands=[]
    for item in read('cms_inputs.csv'):
        f=float(item['fL']);c=float(item['Cparallel']);label=item['label']
        for retention in (0,.25,.5,.75,1.):
            pair=matrices(f,c,retention)
            scale=2*c*retention*np.sqrt(f*(1-f))
            neg=(1-f)/2+scale/np.sqrt(2)
            for name,effects in [('single',None),('two_local',local),('joint',full)]:
                if effects is None:
                    d=np.array([[0.,0.,1.],[0.,0.,1.]])
                    # All single-particle measurements are blind by the marginal check.
                    expected=0.
                else:
                    d=np.array([[np.trace(r@E) for E in effects] for r in pair])
                    expected=scale if name=='joint' else scale/np.sqrt(2)
                close(d.sum(axis=1),np.ones(2))
                assert d.min()>=-1e-13
                metrics=eval_card(d)
                close(metrics[0],expected)
                if name=='two_local':close(d[:,2],(1-f)/2)
                results.append([label,f,c,retention,name,neg,*metrics])
            if retention==1.:
                # Sensitivity at fixed f_L. No joint confidence interval is inferred.
                for cc in (c-float(item['C68minus']),0.,c,c+float(item['C68plus'])):
                    t=2*abs(cc)*np.sqrt(f*(1-f))
                    bands.append([label,f,cc,t,(1+t)/2])
    for f,c,ret in product(np.linspace(0.,1.,11),np.linspace(-1.,1.,21),[0,.25,.5,.75,1.]):
        r=matrices(f,c,ret)
        sweep.append([f,c,ret,2*abs(c)*ret*np.sqrt(f*(1-f)),(1-f)/2+np.sqrt(2)*abs(c)*ret*np.sqrt(f*(1-f))])
    save('zz','benchmark fL C retention readout negativity TV A_max B_max W_max V_for_readout',results)
    save('zz_sensitivity','benchmark fixed_fL C_not_CI TV_joint A_joint',bands)
    save('zz_grid','fL C retention TV_joint negativity',sweep)
    print('Pairs verified:',len(sweep),'setting triples, original 128 blocks retained.')
if __name__=='__main__':run()
