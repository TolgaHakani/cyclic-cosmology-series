"""Standart Python ile geçici klasörde tekrarla. Asılları değiştirme."""
from pathlib import Path
from tempfile import TemporaryDirectory
import shutil
import hashlib
import subprocess
import sys
import csv
from math import isclose
base=Path(__file__).resolve().parent
if __debug__ is False:raise SystemExit('Doğrulama için Python -O kullanmayın.')
for line in (base/'SHA256SUMS').read_text().splitlines():
    expected,filename=line.split('  ',1)
    if hashlib.sha256((base/filename).read_bytes()).hexdigest()!=expected:
        raise RuntimeError('Dosya özeti uyuşmuyor '+filename)

def csvrows(path):
    with path.open(encoding='utf-8-sig',newline='') as f:return list(csv.reader(f,delimiter=';'))
with TemporaryDirectory() as temp:
    p=Path(temp)
    for f in ('sina.py','denetle.py','bellek.py','kayip.py'):
        shutil.copy(base/f,p/f)
        proc=subprocess.run([sys.executable,'-I',str(p/f)],cwd=p,capture_output=True,text=True)
        if proc.returncode:raise RuntimeError(proc.stderr)
        print(proc.stdout.strip().splitlines()[-1])
    files={item.name for item in p.glob('*.csv')}
    assert files=={item.name for item in base.glob('*.csv')}-{'kaynaklar.csv','sorgular.csv'}
    for f in sorted(files):
        a,b=csvrows(base/f),csvrows(p/f)
        if f=='bit.csv':
            assert len(a)==len(b) and a[0]==b[0]
            for x,y in zip(a[1:],b[1:]):
                assert len(x)==len(y) and x[0]==y[0] and all(isclose(float(k),float(l),rel_tol=0,abs_tol=1e-12) for k,l in zip(x[1:],y[1:]))
        else:assert a==b,f
        print(f,'uyumlu',len(a)-1,'satır')
    refs=csvrows(base/'kaynaklar.csv')[1:];q=csvrows(base/'sorgular.csv')[1:]
    assert [r[0] for r in refs]==list(map(str,range(1,85)))
    assert len(set(r[3] for r in refs))==84
    assert len(set(r[2] for r in q))==91
    assert len(files)==18
    assert len(set(r[0] for r in q))==91
    assert (base/'Kaynak_Dizini.html').read_text(encoding='utf-8').count('<article ')==84
    assert 'Kıymaz' in refs[50][1] and refs[50][3].endswith('/854772')
    print('Tüm denetimler geçti.',len(files),'hesap tablosu, 84 kaynak, 91 arama.')
