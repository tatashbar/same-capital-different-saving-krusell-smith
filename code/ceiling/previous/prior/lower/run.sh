#!/bin/sh
set -eu
out=""
if [ "$#" -eq 1 ]; then out="$(realpath -m "$1")"; fi
cd "$(dirname "$0")"
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-3}
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
cp *.py *.cpp forecast.csv "$tmp"
(
cd "$tmp"
for p in tangent conditional
do
    g++ -std=c++17 -O3 -fopenmp -fsanitize=undefined -fno-sanitize-recover=all "$p.cpp" -o "$p"
done
python3 cash.py
python3 band.py
) > "$tmp/checked.txt" 2>&1
diff -u checked.txt "$tmp/checked.txt"
diff -u improved.csv "$tmp/improved.csv"
cat "$tmp/checked.txt"
if [ -n "$out" ]; then cp "$tmp/cash.dat" "$out"; fi
