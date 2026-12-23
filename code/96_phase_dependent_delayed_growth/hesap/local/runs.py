"""Recreate selected new trajectories using 1 to 6 worker processes. Python 3.12."""
from pathlib import Path
import argparse,os,sys,subprocess,shutil,tempfile
from concurrent.futures import ThreadPoolExecutor
here=Path(__file__).resolve().parent
# A: name -> n, lambda, eta, duration, dt, tag, control, records every m steps, filter
A={}
def add(name,n,lam=.5,eta=0,t=24,h=.002,tag='k32',ctrl=0,m=25,kappa=.5):
 A[name]=('evolve.py',[n,lam,eta,t,h,tag,'out/'+name,ctrl,m],kappa,0,.125)
for n in (384,512,768):
 add('g'+str(n),n);add('x'+str(n),n,t=120,m=50)
for n in (1024,1536):
 add('g'+str(n),n,h=.001,m=50);add('n'+str(n),n,h=.001,m=50,kappa=0)
add('n512',512,kappa=0);add('n768',768,kappa=0)
add('check384',384,t=200,h=.004,ctrl=1,m=50)
add('checkseed',512,tag='k32fine');add('checkalt',512,eta=1)
add('checklam',512,lam=.25);add('checkdt',512,h=.001,m=50)
add('xlam',512,t=120,m=50,lam=.25);add('weaker',512,t=120,m=50,kappa=.125)
B={}
def addb(name,n,mix=0.,beta=1/3,t=.3,h=.00025,m=2,kappa=.5,lam=.125):
 B[name]=('flux.py',[n,beta,t,h,'k32','fdata/'+name,m],kappa,mix,lam)
for n in (512,768,1536):addb('fr'+str(n),n)
addb('front',1024);addb('frraw',1024,kappa=0)
addb('orig',768,t=6,h=.001,m=5);addb('half',768,.5,t=6,h=.001,m=5);addb('half2',1024,.5,t=6,h=.001,m=5)
addb('tight',1024,.5,t=5,h=.0005,m=2);addb('changed',768,.5,t=5,h=.001,m=1,lam=.0625)
addb('unfil',1024,.5,t=5,h=.001,m=5,kappa=0)
addb('stiff',768,.5,1.,8,.001,5);addb('stiff2',1024,.5,1.,7,.001,5)
M={}
for key,n,h,m in [('x384',384,.004,25),('x512',512,.003125,32),('x768',768,.002,50),('weaker',512,.003125,32),('xlam',512,.003125,32)]:
 M['more_'+key]=('more.py',[n,A[key][1][1],key,h,m],A[key][2],0,.125)
if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('--jobs',type=int,default=3,choices=range(1,7))
 ap.add_argument('--quick',action='store_true');ap.add_argument('--coarse',action='store_true')
 a=ap.parse_args()
 dest=Path(tempfile.mkdtemp());print('New folder',dest,flush=True)
 for d in ['out','fdata']:(dest/d).mkdir()
 for item in ['evolve.py','flux.py','more.py','k32.npz','k32fine.npz','report.py','runs.py','plots.py']:
  shutil.copy2(here/item,dest/item)
 def work(pair):
  name,(src,args,k,mix,lam)=pair
  env=dict(os.environ,H96_FILTER=str(k),H96_MIX=str(mix),H96_LAM=str(lam))
  with (dest/(name+'.log')).open('w') as log:
   cmd=[sys.executable,'-B',src]+list(map(str,args))
   try:subprocess.run(cmd,env=env,cwd=dest,stdout=log,stderr=subprocess.STDOUT,check=True)
   except subprocess.CalledProcessError:
    if name in ('coarseA','coarseC') and 'invalid solution' in (dest/(name+'.log')).read_text():
     print(name,'expected coarse-grid integration failure',flush=True);return
    raise
  print(name,'finished',flush=True)
 with ThreadPoolExecutor(a.jobs) as pool:
  if a.coarse:
   add('coarseA',384,kappa=0);add('coarseC',96,t=200,h=.01,ctrl=1,m=20)
   list(pool.map(work,[(k,A[k]) for k in ['coarseA','coarseC']]))
  elif a.quick:
   list(pool.map(work,[(k,({**A,**B})[k]) for k in ('g512','front','half')]))
  else:
   list(pool.map(work,{**A,**B}.items()));list(pool.map(work,M.items()))
   for f in ('report.py','plots.py'):subprocess.run([sys.executable,'-B',f],cwd=dest,check=True)
 print(dest)

