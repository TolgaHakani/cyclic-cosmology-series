#!/bin/sh
set -eu
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
python3 channels.py
python3 modes.py
python3 audit.py
python3 expansion.py
python3 figures.py
