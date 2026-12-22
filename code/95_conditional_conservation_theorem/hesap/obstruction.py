import csv
from pathlib import Path
import sympy as s
p=Path(__file__).parent
for tag in ['1e-09','1e-08']:
 rows=list(csv.DictReader((p/f'expanded_S{tag}.csv').open()))
 A=s.Matrix([[int(x[f'A{i}']) for i in range(13)] for x in rows])
 print(tag,'rank',A.rank())
 if tag=='1e-09':
  w=s.Matrix([19,37,67,29,12,12,12,28,95,12,68,24,105]);assert A*w==s.zeros(A.rows,1)
  print('w residual',list(A*w))
 else:
  q=A.T.gauss_jordan_solve(s.eye(13)[:,0])[0];q=q.subs({i:0 for i in q.free_symbols})
  q*=s.ilcm(*(x.q for x in q));assert A.T*q==s.eye(13)[:,0]
  print('row combination',[(rows[i]['candidate_rank'],v) for i,v in enumerate(q) if v]);print('result',list(A.T*q))
