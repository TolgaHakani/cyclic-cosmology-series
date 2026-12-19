"""Numerical comparisons exclude diagnostics and raw logs."""
from geometry import OUT,csv,np
skip=set('relative_error fd_error change err error bc orth projection residual relative_diagnostic'.split())
def read(file):
    with file.open() as f:return list(csv.DictReader(f))
for ref in sorted((OUT.parent/'ref').glob('*.csv')):
    rows=read(ref)
    other=read(OUT/ref.name)
    assert len(rows)==len(other)
    for a,b in zip(rows,other):
        assert a.keys()==b.keys()
        for k,x in a.items():
            if k in skip or (ref.name=='response.csv' and k=='relative'):continue
            if x==b[k]:continue
            assert np.isclose(float(x),float(b[k]),rtol=2e-8,atol=1e-14),(ref.name,k,x,b[k])
    print(ref.name,len(rows),'OK')
