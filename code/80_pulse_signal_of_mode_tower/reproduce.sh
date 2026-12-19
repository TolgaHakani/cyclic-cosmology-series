#!/bin/sh
set -eu
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1
python spectrum.py
python direct.py
python totals.py
python validate.py
python check_cheb.py
python phase_tail.py
python compare.py
