#!/bin/sh
set -eu
cd "$(dirname "$0")"
sha256sum -c PROTOKOL.sha256
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
for test in physics compare baryon order poisson verify third verify3 mix3 alternatives figures
do
    python3 "code/$test.py"
done
