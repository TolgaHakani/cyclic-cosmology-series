"""Summarize one validated, first complete session per independent individual.
The investigator must check eligibility and duplicate submissions separately.
All metrics are descriptive. No identifying fields are collected or needed.
"""
from collections import Counter, defaultdict
from pathlib import Path
from statistics import mean
import csv
import sys

TEST = [(2,6),(2,7),(2,9),(2,10),(2,4),(2,12),(1,3),(1,5),(3,11),(3,13)]
PRACTICE = [(1,8),(1,16),(3,8),(3,16)]*4
COUNTS = {'core':4, 'guard':2, 'control':4}

def classify(m, f):
    if m != 2:
        return 'control'
    return 'guard' if f in (4,12) else 'core'

def read_session(path):
    with open(path,encoding='utf-8-sig',newline='') as fh:
        rows=list(csv.DictReader(fh))
    if len(rows)!=37:
        raise ValueError('Expected 36 decisions and one example')
    s,shown=int(rows[0]['s']),int(rows[0]['informative'])
    if s not in (-3,3) or shown not in (0,1):
        raise ValueError('Invalid condition')
    cards=defaultdict(list)
    hits=Counter()
    for j,r in enumerate(rows,1):
        stage='practice' if j<=16 else 'before' if j<=26 else 'example' if j==27 else 'after'
        m,f=int(r['m']),int(r['f'])
        y=r['method']
        if y not in ('G','T') or (j==27 and y!='T'):
            raise ValueError('Invalid method')
        t=4*m-f+s*int(m==2)
        net=t if y=='T' else 0
        expected=(j,t,net,int(j<=16 or (j==27 and shown)),int(net==max(t,0)),s,shown)
        observed=tuple(int(r[k]) for k in ('step','T_score','actual_score','score_shown','optimal','s','informative'))
        if observed!=expected or r['phase']!=stage:
            raise ValueError(f'Row {j} failed validation')
        cards[stage].append((m,f))
        if stage in ('before','after'):
            hits[stage,classify(m,f)]+=int(net==max(t,0))
    for stage,xs in [('practice',PRACTICE),('example',[(2,8)]),('before',TEST),('after',TEST)]:
        if sorted(cards[stage])!=sorted(xs):
            raise ValueError(f'Invalid card list for {stage}')
    metrics={}
    for stage in ('before','after'):
        for role,n in COUNTS.items():
            metrics[role+'_'+stage]=hits[stage,role]/n
        metrics['W_'+stage]=(metrics['core_'+stage]+metrics['guard_'+stage])/2
    metrics['d']=metrics['core_after']-metrics['core_before']
    return s,shown,metrics

def summarize(paths):
    paths=[Path(p).resolve() for p in paths]
    if len(set(paths))!=len(paths):
        raise ValueError('Same session file supplied more than once')
    cells=defaultdict(list)
    for k,path in enumerate(paths,1):
        s,shown,row=read_session(path)
        cells[s,shown].append(row)
        print('Session', k, 's',s,'shown',shown,row)
    for (s,shown),cell in sorted(cells.items()):
        print('s',s,'shown',shown,'n',len(cell),
              'mean_d',mean(x['d'] for x in cell),
              'mean_W_before',mean(x['W_before'] for x in cell),
              'mean_W_after',mean(x['W_after'] for x in cell))
    if len(cells)!=4:
        print('At least one cell is empty. No group contrast computed.')
        return None
    change=lambda s,i:mean(x['d'] for x in cells[s,i])
    delta=mean(change(s,1)-change(s,0) for s in (-3,3))
    print('Primary descriptive contrast in percentage points',100*delta)
    return delta
if __name__=='__main__':
    if not sys.argv[1:]:
        raise SystemExit('python3 analyze.py SESSION1.csv SESSION2.csv ...')
    summarize(sys.argv[1:])
