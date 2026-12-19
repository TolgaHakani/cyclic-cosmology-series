#!/bin/sh
set -eu
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
python3 qubit.py
python3 response.py
python3 records.py
python3 identities.py
python3 audit.py
python3 check.py
python3 figures.py
