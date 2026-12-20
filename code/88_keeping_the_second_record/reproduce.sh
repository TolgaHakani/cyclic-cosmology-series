#!/bin/sh
set -eu
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
python3 -B code/check.py "$work" > "$work/verification.txt"
for source in results/*; do
    cmp "$source" "$work/${source##*/}"
done
for generated in "$work"/*; do
    test -f "results/${generated##*/}"
done
cat "$work/verification.txt"
echo "PASS: all reference files matched byte for byte."
