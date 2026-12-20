#!/bin/sh
set -eu
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
mkdir "$work/results"
export MPLCONFIGDIR="$work/mplconfig"
python3 -B code/certificate.py "$work/results" >"$work/results/certificate.txt"
python3 -B code/seqproof.py >"$work/results/seqproof.txt"
python3 -B code/born89.py "$work/results"
python3 -B code/seqborn.py "$work/results"
python3 -B code/priors89.py "$work/results"
for file in results/*; do
    cmp "$file" "$work/$file"
done
for generated in "$work"/results/*; do
    test -f "results/${generated##*/}"
done
cat "$work/results/certificate.txt" "$work/results/seqproof.txt"
echo "PASS. All seven reference files reproduced byte for byte."
if [ "$#" -gt 0 ]; then
    if [ "$1" != "--figures" ]; then
        echo "Usage: sh reproduce.sh [--figures]" >&2
        exit 2
    fi
    python3 -B code/fig89.py "$work/figures"
    for file in figures/*.pdf; do
        cmp "$file" "$work/$file"
    done
    echo "PASS. Both figures matched byte for byte."
fi
