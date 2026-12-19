"""Post-run robustness check. No seed selection, no participant outcomes."""
import numpy as np
from replay import tail
from zz import read,save
def run():
    f,c=(float(read('cms_inputs.csv')[0][x]) for x in ('fL','Cparallel'))
    rows=[]
    for i,(name,coef) in enumerate([('single',0.),('two_local',1/np.sqrt(2)),('joint',1.)]):
        p=.5+c*np.sqrt(f*(1-f))*coef
        gen=np.random.Generator(np.random.PCG64(86387+i))
        m=gen.binomial(128,p,100000)
        rate=float((m>=74).mean())
        expected=tail(128,74,p)
        assert abs(rate-expected)<6*(expected*(1-expected)/len(m))**.5
        rows.append([name,86387+i,len(m),p,m.mean()/128,expected,rate,int((m>=74).sum())])
    save('replications','condition seed trials exact_p mean_hit_fraction exact_pr_ge74 observed_pr_ge74 num_ge74',rows)
    print(rows)
if __name__=='__main__':run()
