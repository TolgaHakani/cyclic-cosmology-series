"""Run in any local copy of the package. Reference files are never overwritten."""
import os,sys,subprocess,tempfile,shutil,csv,math,hashlib
from pathlib import Path
p=Path(__file__).resolve().parent
if not __debug__:raise RuntimeError("Do not disable assertions")
if (p/'SHA256SUMS').exists():
    for line in (p/'SHA256SUMS').read_text().splitlines():
        digest,name=line.split('  ',1)
        if hashlib.sha256((p/name).read_bytes()).hexdigest()!=digest:raise RuntimeError(name)
env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1')
with tempfile.TemporaryDirectory() as tmp:
    root=Path(tmp)
    for script in p.glob('*.py'):shutil.copy(script,root)
    for script in ('sinir','kararlilik','ayrik','geri','profil','geri025','kesit6','kesit6025','kip','saat','hiz','sonda','denge','analitik','ozkuvvet','dinamik_tarama','yuksek','hizlitarama'):
        subprocess.run([sys.executable,script+'.py'],cwd=root,check=True,env=env,stdout=subprocess.DEVNULL)
        print(script,'OK',flush=True)
    def compare(x,y):
        if x==y:return True
        return math.isclose(float(x),float(y),rel_tol=2e-7,abs_tol=2e-9)
    assert {f.name for f in root.glob("*.csv")} == {f.name for f in p.glob("*.csv")}
    for f in sorted(p.glob('*.csv')):
        with f.open() as ref,(root/f.name).open() as got:
            a,b=list(csv.reader(ref)),list(csv.reader(got))
        assert len(a)==len(b) and a[0]==b[0],f.name
        for n,(x,y) in enumerate(zip(a,b)):
            assert len(x)==len(y)
            for i,(v,w) in enumerate(zip(x,y)):
                assert compare(v,w),(f.name,n,i,v,w)
        print(f.name,len(a)-1,'OK')
