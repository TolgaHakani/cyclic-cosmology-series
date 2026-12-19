#!/bin/sh
set -eu
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
mkdir -p results
sha256sum -c PROTOKOL.sha256
for name in single transport phase_check passive checks figures
do
  python3 "code/$name.py"
done
python3 check_text.py
