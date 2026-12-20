#!/bin/sh
# Numerical audit only. Neither the stored tables nor the figures are modified.
set -eu
cd "$(dirname "$0")"
for plan in initial scales
do
    printf 'Checking plans/%s/\n' "$plan"
    (cd "plans/$plan" && sha256sum -c PLAN.sha256)
done
trial=$(mktemp -d)
trap 'rm -rf "$trial"' EXIT
trap 'exit 1' HUP INT TERM
mkdir "$trial/code" "$trial/results"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
unset PYTHONOPTIMIZE
for script in check87 pilot87 gap87 one_axis scales extra clock dials trace87 review87
do
    cp "code/$script.py" "$trial/code/"
    printf 'Running %s.py\n' "$script"
    python3 -B "$trial/code/$script.py"
done
python3 -B - "$trial/results" <<'PY'
from pathlib import Path
import sys
def tables(directory):
    return {p.name: p for p in directory.glob('*.csv')}
reference, actual = tables(Path('results')), tables(Path(sys.argv[1]))
if len(reference) != 27 or reference.keys() != actual.keys():
    sys.exit(f'Expected 27 tables. Reference: {len(reference)}. '
             f'Generated: {len(actual)}. Unpaired: {sorted(reference.keys() ^ actual.keys())}')
different = [name for name in sorted(reference) if reference[name].read_bytes() != actual[name].read_bytes()]
if different:
    sys.exit('Byte differences in ' + ', '.join(different))
print('Matched all 27 CSV files byte for byte.')
PY
