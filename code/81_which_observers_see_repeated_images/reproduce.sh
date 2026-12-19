#!/bin/sh
set -eu
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
exe=$(mktemp)
trap 'rm -f "$exe"' EXIT
python3 tables.py
g++ -std=c++17 -O3 bounds.cpp -o "$exe"
"$exe" < sublevels.txt > bounds.csv
python3 check.py
