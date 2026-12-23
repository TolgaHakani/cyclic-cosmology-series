"""Numerical summaries of the saved samples. No interpolation except indicated H turns."""
import sys,csv
from pathlib import Path
import numpy as np
from runs import A,B,M,here
def get(stem):
 return np.genfromtxt(here/(stem+'.csv'),names=True,delimiter=',')
def series(tag):
 x=get('out/'+tag);y=get('out/more_'+tag)
 assert max(abs(x[n][-1]-y[n][0]) for n in x.dtype.names)<1e-11
 return np.r_[x,y[list(x.dtype.names)][1:]]
def dump(name,arr):
 with (here/name).open('w') as out:
  w=csv.DictWriter(out,fieldnames=list(arr[0]));w.writeheader();w.writerows(arr)
def times(x):
 j=np.where(x['H'][1:]*x['H'][:-1]<0)[0]
 return [(i,x['H'][i]/(x['H'][i]-x['H'][i+1])) for i in j]
def at(a,i,r):return a[i]*(1-r)+a[i+1]*r
def noflux(tag,x):
 return dict(tag=tag,n=A[tag][1][0],steps=len(x),t=x['t'][-1],min_r=min(x['min_r']),max_L=max(x['max_L']),dfmin=min(x['min_df']),area_min=min(x['area']),area_max=max(x['area']),a_end=x['bratio'][-1],area_end=x['area'][-1],
     **{key:max(abs(x[key])) for key in ['Hconstraint','Mconstraint','H_max','M_max','c4','balance','work_oldgap','integral_direct','transfer','mean_transfer','poles']})
def first(x,test):
 i=np.where(test)[0]
 return x['t'][i[0]] if len(i)>0 else ''
if __name__=='__main__':
 results=[];tr=[]
 for key in A:
  x=get('out/'+key)
  results.append(noflux(key,x))
  if 'more_'+key in M:
   z=series(key);q=get('out/more_'+key)
   s=noflux(key,z);s['tag']=key+'_all';results.append(s)
   for i,r in times(q):
    tr.append(dict(tag=key,orientation='min' if q['H'][i]<0 else 'max',lower=q['t'][i],upper=q['t'][i+1],**{k:at(q[k],i,r) for k in ['t','bratio','area','T','profile_change','sigma_change','Yshift']}))
 dump('summary_A.csv',results);dump('turns.csv',tr)
 res=[]
 for name in B:
  x=get('fdata/'+name)
  y=x[x['t']<=4]
  res.append(dict(tag=name,n=B[name][1][0],theta=B[name][3],beta=B[name][1][1],
    h=B[name][1][3],sampling=B[name][1][-1]*B[name][1][3],first_qL=first(x,x['max_qL']>=1),first_qr=first(x,x['max_qr']>=1),first_L=first(x,x['max_L']>=0),first_r=first(x,x['min_r']<=0),
    evaluated_until=y['t'][-1],**{k:max(abs(y[k])) for k in ['Hconstraint','Mconstraint','r_balance','L_balance','c4','c4_naive','total_balance','accdiff','poles']}))
 dump('summary_B.csv',res)
 ref=series('x768')
 ctrl=get('out/check384')
 assert max(abs(ctrl['error_a']))<1e-9 and max(ref['max_L'])<0 and min(ref['min_r'])>0
 assert max(abs(ref['balance']))<1e-11 and max(ref['Hconstraint'])<1e-7
 assert .126<=float(next(x for x in res if x['tag']=='front')['first_qL'])<=.127
 assert 4.88<float(next(x for x in res if x['tag']=='tight')['first_qL'])<4.9
 for key in ['x384','x512','weaker','xlam']:
  y=series(key)
  print(key,'max difference in a, area',max(abs(y['bratio']-ref['bratio'])),max(abs(y['area']-ref['area'])))
  assert max(abs(y['bratio']-ref['bratio']))<1e-5
 print('Analytic exterior check max |da|, |dH|',max(ctrl['error_a']),max(ctrl['error_H']))
 print('All checks passed')

