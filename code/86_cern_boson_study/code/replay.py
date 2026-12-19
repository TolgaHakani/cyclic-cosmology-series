"""Single prechosen artificial run. Exactly one sign reading per group.
Rows evaluated at other settings are matched controls, not new evidence."""
from math import comb
from pathlib import Path
import csv
import numpy as np
import zz
def tail(n,k,p):
    return sum(comb(n,j)*p**j*(1-p)**(n-j) for j in range(k,n+1))
def run():
    base=zz.read('new_blocks.csv')
    assert len(base)==128
    n=len(base); k0=74
    assert tail(n,k0,.5)<=.05<tail(n,k0-1,.5)
    draw=np.random.Generator(np.random.PCG64(86386))
    s,u,v=draw.random((3,n))
    signs=np.where(s<.5,1,-1)
    data=zz.read('cms_inputs.csv')[0];f=float(data['fL']);c=float(data['Cparallel'])
    rows=[];res=[]
    for ret in (1.,.5,0.):
        r=zz.matrices(f,c,ret)
        for obs,ops in [('joint',zz.full),('two_local',zz.local),('single',None)]:
            law=np.array([np.trace(r[0]@M) for M in ops]) if ops else np.array([0,0,1.])
            pc,pw,pe=law
            p=pc+.5*pe
            zz.close(p,(1+2*c*ret*np.sqrt(f*(1-f))*{'joint':1.,'two_local':1/np.sqrt(2),'single':0}[obs])/2)
            # u generates correctness including an independent fair tie break.
            # v reconstructs the inconclusive flag conditional on correctness.
            good=u<p
            erased=v<np.where(good,.5*pe/p,.5*pe/(1-p))
            guesses=signs*np.where(good,1,-1)
            count=int(good.sum())
            for row,true,read,blank in zip(base,signs,guesses,erased,strict=True):
                m,fee=int(row['m']),int(row['f'])
                assert 4*m-fee+3*int(true)*int(m==2)==int(row['diff'])
                correct=sum((8-j+3*true>0)==(8-j+3*read>0) for j in (6,7,9,10))
                assert correct==4*int(true==read)
                rows.append([ret,obs,row['block'],true,0 if blank else read,read,correct])
            res.append([ret,obs,p,count,count/n,tail(n,count,.5),tail(n,k0,p)])
    zz.save('replay','retention readout block truth observation_or_zero choice_sign number_correct_among_four',rows)
    zz.save('replay_summary','retention readout model_accuracy hits observed_fraction null_tail power_at_74',res)
    print('Synthetic replay only:',res[0])
if __name__=='__main__':run()
