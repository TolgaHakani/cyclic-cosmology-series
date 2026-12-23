#!/usr/bin/env bash
# Work in a fresh temporary directory and leave the shipped CSV files untouched.
set -eu
cd "$(dirname "$0")"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
work="$(mktemp -d)"
echo "Sonuç klasörü $work"
cp -R IX pos speed flow start bounds density "$work/"
cp verify.py "$work/"
cd "$work"
find . -name '*.csv' ! -path './IX/*' -delete
rm -f density/profiles*.npz
g++ -O3 -std=c++17 -fPIC -shared IX/h96_flow/force.cpp -o IX/h96_flow/force.so
python3 density/density.py IX
python3 density/freedom.py IX
python3 pos/refine88.py IX
python3 speed/velocity.py IX
python3 bounds/conservative.py IX
python3 speed/velocity.py IX bounds/windows.csv bounds
python3 start/start.py IX density
python3 flow/external.py IX density
python3 flow/rest.py IX density
python3 verify.py
echo "Çıktılar $work"

