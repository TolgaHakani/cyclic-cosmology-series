"""Fast consistency checks on saved CSV results. No ODE integration."""
from pathlib import Path
import csv
import math

def read(name):
    with (Path(__file__).resolve().parent/name).open() as fp:
        return list(csv.DictReader(fp))

def close(a,b):
    assert math.isclose(float(a),float(b),rel_tol=2.e-13,abs_tol=2.e-19), (a,b)

def predictions(row):
    h,r,l,a,k = (float(row[name]) for name in ('W_H','W_r','W_L','W_a','W_K'))
    return dict(E=h+r+l, rho=h+a, **{'3H2':h+a+k,'3K_a2':-k}, r=a-r, L=-l)

summary = read('summary.csv')
balances = read('balances.csv')
series = read('integer.csv')
assert len(summary)==2 and len(balances)==12 and len(series)==2402
assert [r['tag'] for r in summary]==['k32','k32matched']
assert abs(float(summary[0]['N0'])/float(summary[1]['N0'])-1.) < 1.e-8
for info in summary:
    tag = info['tag']
    rows = [r for r in series if r['tag']==tag]
    assert [int(r['tau']) for r in rows]==list(range(1201))
    pred = [predictions(r) for r in rows]
    cf = max(abs((float(r['3H2'])+float(r['3K_a2'])-float(r['rho']))/(3*float(info['kappa']))) for r in rows)
    close(cf,info['max_CF_integer'])
    assert cf < 1.e-9 and float(info['max_abs_dS']) < 1.e-4
    for field in pred[0]:
        result, = [r for r in balances if r['tag']==tag and r['field']==field]
        x = [float(r[field]) for r in rows]
        error = [val-x[0]-p[field] for val,p in zip(x,pred)]
        for a,row in zip(error,rows):
            close(a,row['res_'+field])
        close(x[-1]-x[0],result['delta'])
        close(min(x),result['min_integer'])
        close(max(x),result['max_integer'])
        close(pred[-1][field],result['integrated'])
        close(error[-1],result['residual_end'])
        close(max(map(abs,error)),result['max_abs_res_integer'])
        assert max(map(abs,error)) < 1.e-10
    print(tag,'1201 checkpoints OK')
