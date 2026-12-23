"""Exact discriminant and an explicit small-coupling example. No cosmological parameters."""
from pathlib import Path
import sympy as s
import csv
t,h,L=s.symbols('t h L',real=True)
M=s.diag(-1,1,1); W=s.Matrix([[-1,-s.Rational(1,10),0],[-s.Rational(1,10),s.Rational(6,5)+h*t**2,t],[0,t,4]])
p=[(M[:d,:d]*W[:d,:d]).charpoly(L).as_expr() for d in (2,3)]
# SymPy may recreate the polynomial generator without assumptions
p=[z.subs(next(v for v in z.free_symbols if v.name=='L'),L) for z in p]
disc=[s.factor(s.discriminant(f,L)) for f in p]
assert s.simplify(disc[0]-h*t**2*(s.Rational(2,5)+h*t*t))==0
assert s.expand(disc[1]).coeff(t,2).factor()==s.factor(s.Rational(24389,25000)*(29*h-10))
print('D2 =',disc[0],'\nD3 =',disc[1])
c=s.Rational(294,10000); a=s.Rational(1,5000)/c**2
assert 0<a<s.Rational(10,29)
rows=[]
for d,poly in enumerate(p,2):
    f=poly.subs({t:c,h:a})
    det=s.discriminant(f,L)
    assert s.sign(det)==(1 if d==2 else -1)
    for lam in s.nroots(f,n=35):
        w=s.sqrt(lam).evalf(28)
        rows.append(dict(d=d,h=str(a),coupling=str(c),D=str(det),
             eigenvalue_real=float(s.re(lam)),eigenvalue_imag=float(s.im(lam)),
             freq_real=float(s.re(w)),freq_imag=float(s.im(w))))
    print(d,det,[(r['freq_real'],r['freq_imag']) for r in rows if r['d']==d])
with Path(__file__).with_suffix('.csv').open('w') as f:
    w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
