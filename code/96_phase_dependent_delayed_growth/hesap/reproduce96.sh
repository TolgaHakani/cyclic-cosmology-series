#!/usr/bin/env bash
# In an extracted COPY. "check" reads archived trajectories, "full" reintegrates them.
set -euo pipefail
cd "$(dirname "$0")"
root="$PWD"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
mode="$1"
case "$mode" in check|full) ;; *) echo "usage: bash reproduce96.sh check | full"; exit 2;; esac
sha256sum --check --quiet SHA256SUMS
python3 tr/verifyarc.py
python3 tr/denetle.py
z="$root/Hesaplar/H96_Dokuzuncu_Hesap.zip"
python3 Ek_Kontrol/check_archive.py "$z"
python3 extra96/aug/verify.py
python3 extra96/tests/signed_modes.py
python3 extra96/tests/linearization.py
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
unzip -q "$z" -d "$work"
ix="$work/H96_Dokuzuncu_Hesap"
g++ -std=c++17 -O3 -fPIC -shared "$ix/h96_flow/force.cpp" -o "$ix/h96_flow/force.so"
if [[ "$mode" == full ]]; then
 (cd Ek_Kontrol; for r in k32 k32matched; do python3 crosscheck.py "$ix" "$r"; done; python3 check_archive.py "$z")
 (cd extra96/position; python3 refine.py "$ix")
 (cd extra96/balance; python3 energy_balance.py "$ix")
 (cd extra96/aug; for r in k32 k32matched; do python3 augmented.py "$ix" "$r"; done; python3 report.py "$ix"; python3 verify.py)
 (cd extra96/time; for r in k32 k32matched z0_03910 z1_04220 plus minus plus423 minus423 plustight minustight plus423tight minus423tight; do python3 extend.py "$ix" "$r"; done)
 (cd extra96/paired; for r in z0_03920 k32; do python3 actions.py "$ix" "$r"; done; python3 actions.py "$ix" z0_03920 tight)
 (cd extra96/scope; python3 short64.py "$ix")
 (cd extra96/long64; for r in k32 k32matched; do python3 full64.py "$ix" "$r" 1200; done; for r in z0_03920 z1_04220; do python3 full64.py "$ix" "$r" 1056; done)
fi
python3 Ek_Kontrol/constraint_check.py "$ix"
(cd extra96/tests; python3 amplitude.py "$ix"; python3 ordering.py "$ix")
(cd extra96/position; python3 position.py "$ix")
(cd extra96/enclosure; python3 enclosure.py "$ix")
(cd extra96/time; python3 report.py "$ix"; python3 compare.py "$ix")
(cd extra96/paired; python3 report.py "$ix")
(cd extra96/scope; python3 scope.py "$ix"; python3 windows.py "$ix")
(cd extra96/long64; python3 report.py "$ix"; python3 flux.py "$ix")
(cd extra96/momentum; python3 momentum.py "$ix"; python3 repair.py "$ix"; python3 scale.py "$ix")
(cd extra96/density; python3 density.py "$ix"; python3 spectral.py; python3 conservation.py "$ix"; python3 pressure.py "$ix"; python3 freedom.py "$ix"; python3 density.py "$ix" --full64)
python3 tr/sekiller.py
python3 en/figures.py
python3 extra96/figures.py "$ix"
echo "OK"
