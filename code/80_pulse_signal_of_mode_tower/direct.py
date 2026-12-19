from spectrum import *
from start import data,project
from subprocess import run
from concurrent.futures import ThreadPoolExecutor
run(['g++','-O3','-std=c++17','solve.cpp','-o','solve'],check=True)
def batch(r):
    modes=[u for u in csv.DictReader(open(OUT/'spectrum.csv')) if float(u['r'])==r]
    jobs=[];keys=[]
    for rate,width in [(.01,0),(.1,0),(1,0),(.1,1),(.1,3),(.1,9)]:
        for u in modes:
            n=int(u['n']);mu=float(u['mu']);ratio=mu/float(modes[0]['mu'])
            h=.01/mu;g=rate/ratio;s=width*ratio
            a,b=data(h)
            for dt,end in ([(2,32),(1.5,34)] if n<3 else [(2,32)]):
                jobs.append(' '.join(map(str,[h,g,s,a,b,dt,end])))
                keys.append((n,rate,width,dt))
    values=run(['./solve'],input='\n'.join(jobs)+'\n',capture_output=True,text=True,check=True).stdout.splitlines()
    rows=[]
    for (n,rate,width,dt),v in zip(keys,values,strict=True):
        l,y,p=map(float,v.split())
        amp=np.linalg.norm(project(l)@[y,p])
        if dt==2:rows.append(dict(r=r,n=n,rate=rate,width=width,amp=amp,change=''))
        else:
            rows[-1]['change']=abs(amp/rows[-1]['amp']-1)
            assert rows[-1]['change']<1e-6
    print('finished',r,flush=True)
    return rows
with ThreadPoolExecutor(4) as pool:write('direct',sum(pool.map(batch,[1,2,5,10]),[]))
