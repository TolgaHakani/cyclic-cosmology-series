from spectrum import OUT,np,csv
def read(path):
    with path.open() as f:return list(csv.DictReader(f))
for ref in sorted((OUT.parent/'ref').glob('*.csv')):
    expected=read(ref);result=read(OUT/ref.name)
    assert len(expected)==len(result)
    for x,y in zip(expected,result):
        assert x.keys()==y.keys()
        for k in x:
            if k in ('relative_error','grid_change','change','max_grid','projection_gap'):continue
            if x[k]==y[k]:continue
            assert np.isclose(float(x[k]),float(y[k]),rtol=1e-6,atol=1e-17),(ref,k,x[k],y[k])
    print(ref.name,len(result),'OK')
