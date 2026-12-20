#!/bin/sh
set -eu
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
mkdir -p data
python3 code/seq_gap_check.py >data/exact.txt
python3 code/adaptive90check.py >data/contraction.txt
python3 code/phasecheck.py >data/phase.txt
python3 code/born90.py >data/born90.txt
cat data/exact.txt data/contraction.txt data/phase.txt data/born90.txt
