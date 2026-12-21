#!/bin/sh
set -eu
cd "$(dirname "$0")"
PY="${PYTHON:-python3}"
work="$(mktemp -d)"
trap 'rm -rf "$work"' EXIT
cp -R code "$work/"
base="$PWD/code"
cd "$work/code/secim"
"$PY" gecis.py >/dev/null
"$PY" dayaniklilik.py >kesin.txt
"$PY" okur.py >okur.txt
"$PY" kaynak.py >kaynak.txt
"$PY" kontrol92.py >kontrol92.txt
"$PY" kopru.py >kopru.txt
for f in *.txt *.csv *.json; do cmp "$f" "$base/secim/$f" || { echo "Review numerical environment and $f";exit 1; };done
cd ../teknik
"$PY" test.py >denetim.txt
"$PY" ters.py >ters.txt
for f in *.txt *.csv;do
  if [ "$f" = denetim.txt ]; then
    # Line 1 records the local NumPy/SciPy versions; compare the results only.
    tail -n +2 "$f" >"$work/res.txt"; tail -n +2 "$base/teknik/$f" >"$work/ref.txt"
    cmp "$work/res.txt" "$work/ref.txt" || { echo "Review numerical environment and $f";exit 1; }
  else
    cmp "$f" "$base/teknik/$f" || { echo "Review numerical environment and $f";exit 1; }
  fi
done
echo "All checks passed (15 generated files)."

