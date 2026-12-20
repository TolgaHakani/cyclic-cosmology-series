#!/bin/sh
set -eu
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1
export PYTHONUTF8=1
workdir=$(mktemp -d)
trap 'rm -rf "$workdir"' EXIT
cp -R original extension boundary "$workdir"/
(cd "$workdir/original" && python3 kontrol.py > sonuc.txt && python3 sinama.py > yeni_sonuc.txt && python3 kubit.py > kubit_sonuc.txt)
(cd "$workdir/extension" && python3 test.py > results.txt)
(cd "$workdir/boundary" && python3 check.py > results.txt)
for f in original/yapay_128.csv original/yeni_384.csv original/tum_kosullar.csv original/kubit.csv original/sonuc.txt original/yeni_sonuc.txt original/kubit_sonuc.txt extension/grid.csv extension/power.csv extension/results.txt boundary/comparison.csv boundary/pointwise.csv boundary/cross.csv boundary/results.txt; do
    cmp "$f" "$workdir/$f" || { echo "Compare numerical precision and package versions: $f"; exit 1; }
    echo "OK $f"
done
python3 ratios/verify.py > "$workdir/ratios.txt"
cmp ratios/results.txt "$workdir/ratios.txt"
echo "OK ratios/results.txt"
mkdir "$workdir/cosmos"
cp cosmos/bins.csv cosmos/compare.py "$workdir/cosmos/"
(cd "$workdir/cosmos" && python3 compare.py >results.txt)
for f in models.csv onset.csv results.txt; do
    cmp "cosmos/$f" "$workdir/cosmos/$f"
    echo "OK cosmos/$f"
done
python3 formation/check.py > "$workdir/formation.txt"
cmp formation/results.txt "$workdir/formation.txt"
echo "OK formation/results.txt"
mkdir "$workdir/qubit_onset"
cp qubit_onset/test.py "$workdir/qubit_onset/"
(cd "$workdir/qubit_onset" && python3 test.py >results.txt)
for f in distance.csv results.txt; do
    cmp "qubit_onset/$f" "$workdir/qubit_onset/$f"
    echo "OK qubit_onset/$f"
done
python3 logic/check.py > "$workdir/logic.txt"
cmp logic/results.txt "$workdir/logic.txt"
echo "OK logic/results.txt"
mkdir "$workdir/symmetry"
cp symmetry/check.py "$workdir/symmetry/"
(cd "$workdir/symmetry" && python3 check.py >results.txt)
for f in results.txt signed.csv; do
    cmp "symmetry/$f" "$workdir/symmetry/$f"
    echo "OK symmetry/$f"
done
mkdir "$workdir/th_kubit"
cp th_kubit/check.py "$workdir/th_kubit/"
(cd "$workdir/th_kubit" && python3 check.py >results.txt)
for f in results.txt contrast.csv onset_contrast.csv; do
    cmp "th_kubit/$f" "$workdir/th_kubit/$f"
    echo "OK th_kubit/$f"
done
