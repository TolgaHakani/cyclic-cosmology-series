"""Two preparations with identical untagged pairs. Conditional labels are synthetic."""
from pathlib import Path
import numpy as np
import zz
def run():
    row=zz.read('cms_inputs.csv')[0]
    p,c=float(row['fL']),float(row['Cparallel'])
    out=[]
    def rho(p,c):
        v=np.zeros((9,9))
        v[4,4]=p
        v[0,0]=v[8,8]=v[0,8]=v[8,0]=(1-p)/2
        v[4,0]=v[4,8]=v[0,4]=v[8,4]=-c*np.sqrt(p*(1-p)/2)
        zz.close(v.trace(),1)
        assert np.linalg.eigvalsh(v).min()>=-1e-13
        return v
    for f in (0,.25,p,.75,1):
        for C in (-1,-.6,0,c,.6,1):
            for d in (0.,min(abs(C),1-abs(C)),1-abs(C)):
                X,Y=rho(f,C+d),rho(f,C-d)
                R=rho(f,C)
                zz.close((X+Y)/2,R)
                tagged=zz.trace_dist(X,Y)
                zz.close(tagged,2*d*np.sqrt(f*(1-f)))
                delta=zz.trace_dist((X+Y)/2,R)
                assert delta<1.e-13
                P,Q=([np.trace(E@state) for E in zz.full] for state in (X,Y))
                zz.close(sum(max(a,b) for a,b in zip(P,Q)),1+tagged)
                mean=np.trace(zz.jx2@R)
                zz.close(mean,-np.sqrt(2)*C*np.sqrt(f*(1-f)))
                if f==p and C==c:
                    out.append([p,c,d,c+d,c-d,mean,tagged,(1+tagged)/2,0])
    zz.save('untagged','p C delta c_plus c_minus Q_avg t_if_labeled A_if_labeled t_between_unlabeled_models',out)
    print('90 comparisons of mixtures passed; central benchmark',out[1])
if __name__=='__main__':run()
