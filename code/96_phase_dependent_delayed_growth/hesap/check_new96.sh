#!/usr/bin/env bash
# On an untouched extraction, run: bash check_new96.sh [jobs=2]
# Uses archived trajectories and reintegrates six reverse windows and checks initial derivatives with short RK4 steps.
set -euo pipefail
cd "$(dirname "$0")"
root=$PWD
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
unset PYTHONOPTIMIZE H96_FILTER H96_MIX H96_LAM
for d in . pos local; do (cd "$d"; sha256sum --check --quiet SHA256SUMS); done
work=$(mktemp -d)
trap 'rm -rf -- "$work"' EXIT
work=$(cd "$work"; pwd -P)
unzip -q Hesaplar/H96_Dokuzuncu_Hesap.zip -d "$work"
ix="$work/H96_Dokuzuncu_Hesap"
(cd "$ix"; sha256sum --check --quiet SHA256SUMS)
g++ -std=c++17 -O3 -fPIC -shared "$ix/h96_flow/force.cpp" -o "$ix/h96_flow/force.so"
mkdir "$work/tests"
cp tests/*.py "$work/tests/"
cp -R local "$work/"
chmod -R u+w "$work/local"
rm -f "$work/local/"{summary_A,summary_B,turns}.csv
ln -s "$root/extra96" "$work/extra96"
(cd pos; python3 -B verify.py)
(cd "$work/local"; python3 -B report.py)
cd "$work/tests"
python3 -B first.py "$ix"
python3 -B free_split.py
python3 -B exchange.py "$ix"
python3 -B pointwise.py "$ix" --compare ../extra96
python3 -B window_audit.py "$ix" ../extra96
python3 -B reverse96.py "$ix" ../extra96/time --jobs "${1:-2}"
cd "$work"
python3 -B - "$root" <<'PY'
import csv, math, sys
from pathlib import Path
import numpy as np
ref=Path(sys.argv[1])
def rows(p):
    with p.open(newline='') as f: return list(csv.reader(f))
def same(x,y):
    if x==y: return True
    try: return math.isclose(float(x),float(y),rel_tol=1e-7,abs_tol=1e-10)
    except ValueError: return False
files=sorted(Path('tests').glob('*.csv')) + [Path('local')/(f+'.csv') for f in ('summary_A','summary_B','turns')]
assert len(files)==16
for p in files:
    out,base=rows(p),rows(ref/p)
    assert out[0]==base[0] and len(out)==len(base), p
    for i,(a,b) in enumerate(zip(out[1:],base[1:]),2):
        assert len(a)==len(b)==len(out[0]), (p,i)
        for k,x,y in zip(out[0],a,b):
            # The index attaining roundoff noise can vary across BLAS builds.
            if k.endswith('_tau') and max(abs(float(r[out[0].index(k[:-4])])) for r in [a,b]) < 1e-11: continue
            assert same(x,y), (p,i,k,x,y)
windows=sorted(Path('tests').glob('*.npz'))
assert len(windows)==6
for p in windows:
    with np.load(p) as a, np.load(ref/p) as b:
        assert set(a.files)==set(b.files),p
        for k in a.files:
            np.testing.assert_allclose(a[k],b[k],rtol=1e-7,atol=1e-10,err_msg=f'{p} {k}')
print('OK: 16 regenerated tables, 6 reverse windows. The original files were not modified.')
PY
