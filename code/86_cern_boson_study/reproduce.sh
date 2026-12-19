#!/bin/sh
set -eu
cd "$(dirname "$0")"
export PYTHONDONTWRITEBYTECODE=1
export OPENBLAS_NUM_THREADS=1
mkdir -p results
sha256sum -c data/synthetic_plan.sha256
python3 -B check_text.py
for item in verify value carrier pair zz replay replication source controls witness untagged figure
do
  python3 -B "code/$item.py"
done
if command -v node >/dev/null 2>&1; then
  (
     cd form
     dir=$(mktemp -d)
     trap 'rm -f "$dir"/fixture_*.csv; rmdir "$dir"' EXIT
     node test.cjs "$dir"
     python3 -B analyze.py "$dir"/fixture_*.csv
  )
else
  echo 'HTML smoke test skipped. Node.js is not available.'
fi
