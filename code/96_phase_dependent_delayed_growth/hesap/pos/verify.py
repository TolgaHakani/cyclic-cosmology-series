"""Sanity and numerical regression checks, not validated interval arithmetic."""
from pathlib import Path
import csv
base=Path(__file__).resolve().parent
def get(f):
 with (base/(f+'.csv')).open() as stream: return list(csv.DictReader(stream))
a=get('pos/local_intervals')
assert len(a)==88 and sum(r['category']=='inside' for r in a)==8
assert max(float(r['peak']) for r in a)<.270701
for cat,bound,func,t in [('inside','max_U',max,.25),('outside','min_L',min,.25)]:
 rows=[r for r in get('pos/subdivision') if r['category']==cat and int(r['n'])==8]
 x=func(float(r[bound]) for r in rows)
 assert x<t if cat=='inside' else x>t
print('8 and 66 intervals classified')
a=get('bounds/conservative')
assert len(a)==100 and sum(int(r['min_n'])==0 for r in a)==14
assert max(float(r['upper256']) for r in a)<.270732
for path in ['speed','bounds']:
 v=get(path+'/velocity_windows')
 assert len(v)==14 and sum(r['kind']=='exit' for r in v)==7
 assert min(float(r['strict_deviation_limit']) for r in v)>.008
 assert max(float(r['max_sampled_deviation']) for r in v)<.0013
for tag in ['k32','k32fine']:
 t=[r for r in get('flow/external') if r['run']==tag]
 assert len(t)==51 and [int(r['tau']) for r in t if float(r['max_negative'])>0]==[648,672,864,1032,1056,1176,1200]
 assert abs(float(t[0]['gap_min'])-1.00177)<.0001
 [q]=[r for r in get('flow/rest') if r['tag']==tag and r['choice']=='mean']
 assert float(q['Einstein_absmax'])<1e-9 and float(q['weak_rel'])<.001
 [r]=[r for r in get('flow/second') if r['run']==tag and r['choice']=='mean']
 assert 1.27e-7<float(r['obstruction'])<1.29e-7 and float(r['central_error'])<1e-18
 assert float(r['maxwork'])< -6.5e-9 and float(r['rate_rL'])>7e-8
 print(tag,r['obstruction'],r['rate_rL'],r['central_error'],r['maxwork'])
print('OK')

